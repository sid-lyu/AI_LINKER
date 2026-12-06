#!/usr/bin/env python3
"""Non-enumerated beam search over a ~10^9 conjugate space.

Space:
    104 fragments x 4 linker positions x 5 linker classes x 6 architectures
    = 3.51e9 theoretical combinations (estimated ~1.04e9 valid/unique).

The space is NOT materialized.  Instead:
    1. beam search builds 4-fragment linkers step by step, keeping top-B
       partial linkers per class;
    2. only the final beam linkers are assembled into full conjugates;
    3. a distilled surrogate (trained on Chemprop seed/eval labels) ranks them;
    4. only the top N are scored by Chemprop;
    5. final consensus/LCB ranking.

Outputs:
    data/processed/beam_linkers.csv
    data/processed/beam_conjugates.csv
    results/predictions/beam_conjugates_chemprop.csv
    results/metrics/beam_search_top100.csv
    reports/beam_search_billion.md

Run (full):
    python scripts/22_beam_search_billion.py --beam-width 1500 --fragments 104

Smoke test:
    python scripts/22_beam_search_billion.py --beam-width 50 --fragments 12 --top-chemprop 200
"""

from __future__ import annotations

import argparse
import importlib.util
import multiprocessing as mp
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]


def load_lib17():
    spec = importlib.util.spec_from_file_location(
        "lib17", ROOT / "scripts/17_build_large_library.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


LIB17 = load_lib17()
FRAGMENTS_ALL = LIB17.build_fragments()


def partial_score(smiles: str) -> float | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    heavy = mol.GetNumHeavyAtoms()
    if heavy < 5:
        return None
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    clogp = Crippen.MolLogP(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    hetero = rdMolDescriptors.CalcNumHeteroatoms(mol)
    frac_csp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    frac_hetero = hetero / heavy
    tpsa_per_atom = tpsa / heavy
    rot_per_atom = rot / heavy
    score = (
        0.40 * frac_hetero
        + 0.30 * min(tpsa_per_atom, 0.8)
        - 0.20 * (clogp / heavy)
        - 0.10 * rot_per_atom
        + 0.10 * frac_csp3
    )
    if heavy > 45:
        score -= 0.2
    if clogp > 8:
        score -= 0.2
    return float(score)


def expand_chunk(args):
    prefix, seq, fragments = args
    out = []
    for frag in fragments:
        smi = prefix + seq + frag + "C"
        score = partial_score(smi)
        if score is not None:
            out.append((score, seq + frag))
    return out


def beam_search_class(prefix, suffix, fragments, beam_width, n_steps, pool):
    beam = []
    for frag in fragments:
        score = partial_score(prefix + frag + "C")
        if score is not None:
            beam.append((score, frag))
    beam.sort(reverse=True)
    beam = beam[:beam_width]
    print(f"    step 1: {len(beam)} partial linkers", flush=True)

    for step in range(2, n_steps + 1):
        tasks = [(prefix, seq, fragments) for _, seq in beam]
        candidates = []
        for result in pool.imap_unordered(expand_chunk, tasks, chunksize=8):
            candidates.extend(result)
        # dedupe by sequence (exact); different sequences with same molecule are
        # allowed and will be deduped later at the full-conjugate stage.
        best = {}
        for score, seq in candidates:
            if seq not in best or score > best[seq]:
                best[seq] = score
        beam = sorted(((s, q) for q, s in best.items()), reverse=True)[:beam_width]
        print(f"    step {step}: {len(beam)} partial linkers", flush=True)

    final = []
    for score, seq in beam:
        smi = prefix + seq + suffix
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            final.append((score, Chem.MolToSmiles(mol, isomericSmiles=True)))
    return final


def assemble_conjugates(linkers_by_class, workers):
    """Assemble full conjugates only for the beam linkers."""
    tasks = []
    for architecture, (linker_class, *_rest) in LIB17.ARCH_SPECS.items():
        linkers = linkers_by_class.get(linker_class, [])
        for i in range(0, len(linkers), 200):
            tasks.append((architecture, linkers[i : i + 200]))
    records = []
    seen = set()
    if workers <= 1:
        for task in tasks:
            for rec in LIB17.process_chunk(task):
                if rec["SMILES"] not in seen:
                    seen.add(rec["SMILES"])
                    records.append(rec)
    else:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=workers, initializer=_init_lib17_worker) as pool:
            for result in pool.imap_unordered(_process_chunk_worker, tasks):
                for rec in result:
                    if rec["SMILES"] not in seen:
                        seen.add(rec["SMILES"])
                        records.append(rec)
    return records


def _init_lib17_worker():
    global LIB17
    LIB17 = load_lib17()


def _process_chunk_worker(task):
    return LIB17.process_chunk(task)


def descriptor_row(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {}
    out = {}
    for name, fn in LIB17_DESCRIPTORS.items():
        try:
            val = float(fn(mol))
            out[name] = val if np.isfinite(val) else np.nan
        except Exception:
            out[name] = np.nan
    return out


def load_descriptor_defs():
    spec = importlib.util.spec_from_file_location(
        "desc_baseline", ROOT / "scripts/02_train_descriptor_baseline.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


DESC_MODULE = load_descriptor_defs()
LIB17_DESCRIPTORS = DESC_MODULE.DESCRIPTORS
DESCRIPTOR_NAMES = list(DESC_MODULE.DESCRIPTORS)


def zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if std == 0 or not np.isfinite(std):
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - series.mean()) / std


def build_surrogate(root: Path):
    """Train XGBoost on Chemprop seed+eval labels -> composite."""
    from xgboost import XGBRegressor

    seed = pd.read_csv(root / "data/processed/large_recall_seed.csv")
    eval_ = pd.read_csv(root / "data/processed/large_recall_eval.csv")
    sp = pd.read_csv(root / "results/predictions/large_recall_seed_chemprop.csv")[["ID", "logS", "logS_unc"]]
    ep = pd.read_csv(root / "results/predictions/large_recall_eval_chemprop.csv")[["ID", "logS", "logS_unc"]]
    seed = seed.merge(sp, on="ID").merge(
        pd.read_csv(root / "data/processed/merged_large_conjugates.csv", usecols=["ID", "msa2_linkage", "sn38_linkage", "cLogP", "TPSA", "synth_score"]),
        on="ID",
    )
    eval_ = eval_.merge(ep, on="ID").merge(
        pd.read_csv(root / "data/processed/merged_large_conjugates.csv", usecols=["ID", "msa2_linkage", "sn38_linkage", "cLogP", "TPSA", "synth_score"]),
        on="ID",
    )
    msa2_release = {"amide": 0.3, "ester": 0.7}
    sn38_release = {"carbonate": 0.9, "ester": 0.6, "carbamate": 0.4}
    for frame in [seed, eval_]:
        frame["release_score"] = (
            frame["msa2_linkage"].map(msa2_release) * 0.5
            + frame["sn38_linkage"].map(sn38_release) * 0.5
        )
        frame["pred_std"] = np.sqrt(frame["logS_unc"].clip(lower=0))
    train = pd.concat([seed, eval_], ignore_index=True)
    train["sol_z"] = zscore(train["logS"])
    train["release_z"] = zscore(train["release_score"])
    train["polarity_z"] = zscore(train["TPSA"])
    train["lipo_z"] = zscore(-train["cLogP"])
    train["synth_z"] = zscore(train["synth_score"])
    train["unc_z"] = zscore(-train["pred_std"])
    train["oracle_composite"] = (
        0.30 * train["sol_z"] + 0.25 * train["release_z"] + 0.15 * train["polarity_z"]
        + 0.10 * train["lipo_z"] + 0.10 * train["synth_z"] + 0.10 * train["unc_z"]
    )

    feat_train = pd.read_csv(root / "data/processed/descriptor_features.csv")
    tr = feat_train[feat_train.split == "train"]
    medians = tr[DESCRIPTOR_NAMES].median()
    lower = np.nanpercentile(tr[DESCRIPTOR_NAMES].values, 0.1, axis=0)
    upper = np.nanpercentile(tr[DESCRIPTOR_NAMES].values, 99.9, axis=0)

    feats = pd.DataFrame([descriptor_row(s) for s in train["SMILES"].astype(str)])
    feats = feats.replace([np.inf, -np.inf], np.nan)
    X = feats[DESCRIPTOR_NAMES].fillna(medians).fillna(0.0).values.astype(np.float64)
    X = np.clip(X, lower, upper)
    model = XGBRegressor(
        n_estimators=400, max_depth=4, learning_rate=0.05,
        subsample=0.85, colsample_bytree=0.8, reg_lambda=1.0,
        random_state=42, n_jobs=-1, tree_method="hist",
    )
    model.fit(X, train["oracle_composite"].values)
    return model, medians, lower, upper


def predict_surrogate(model, medians, lower, upper, frame: pd.DataFrame) -> np.ndarray:
    feats = pd.DataFrame([descriptor_row(s) for s in frame["SMILES"].astype(str)])
    feats = feats.replace([np.inf, -np.inf], np.nan)
    X = feats[DESCRIPTOR_NAMES].fillna(medians).fillna(0.0).values.astype(np.float64)
    X = np.clip(X, lower, upper)
    return model.predict(X)


def run_chemprop(input_csv: Path, output_csv: Path):
    model_paths = [
        str(ROOT / f"models/chemprop_solubility_ensemble/model_{i}/best.pt") for i in range(5)
    ]
    cmd = [
        "chemprop", "predict", "-i", str(input_csv), "-o", str(output_csv),
        "-s", "SMILES", "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble", "--accelerator", "gpu", "--devices", "1",
    ]
    print("Running Chemprop on shortlist...", flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--beam-width", type=int, default=1500)
    parser.add_argument("--fragments", type=int, default=104)
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--top-chemprop", type=int, default=2000)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    args = parser.parse_args()

    t0 = time.time()
    fragments = FRAGMENTS_ALL[: args.fragments]
    print(f"Fragments: {len(fragments)}; beam width: {args.beam_width}; steps: {args.steps}", flush=True)

    linker_classes = {
        "amino_alcohol": ("N", "O"),
        "diol": ("O", "O"),
        "amino_acid": ("N", "C(=O)O"),
        "hydroxy_acid": ("O", "C(=O)O"),
        "diamine": ("N", "N"),
    }

    ctx = mp.get_context("fork")
    linkers_by_class = {}
    with ctx.Pool(processes=args.workers) as pool:
        for name, (prefix, suffix) in linker_classes.items():
            print(f"  beam search: {name}", flush=True)
            final = beam_search_class(prefix, suffix, fragments, args.beam_width, args.steps, pool)
            linkers_by_class[name] = [smi for _, smi in final]
            print(f"    final linkers: {len(linkers_by_class[name])}", flush=True)

    linker_rows = []
    for name, linkers in linkers_by_class.items():
        for smi in linkers:
            linker_rows.append({"linker_class": name, "linker": smi})
    pd.DataFrame(linker_rows).to_csv(ROOT / "data/processed/beam_linkers.csv", index=False)

    print("Assembling full conjugates from beam linkers...", flush=True)
    records = assemble_conjugates(linkers_by_class, args.workers)
    conj = pd.DataFrame(records)
    conj = conj.drop_duplicates(subset=["SMILES"]).reset_index(drop=True)
    conj.insert(0, "ID", [f"BEAM-{i:06d}" for i in range(1, len(conj) + 1)])
    conj.to_csv(ROOT / "data/processed/beam_conjugates.csv", index=False)
    print(f"Full conjugates: {len(conj):,}", flush=True)

    # Surrogate ranking
    print("Training distilled surrogate...", flush=True)
    model, medians, lower, upper = build_surrogate(ROOT)
    conj["surrogate_score"] = predict_surrogate(model, medians, lower, upper, conj)
    conj = conj.sort_values("surrogate_score", ascending=False).reset_index(drop=True)
    shortlist = conj.head(args.top_chemprop).copy()
    shortlist[["ID", "SMILES"]].to_csv(ROOT / "data/processed/beam_shortlist.csv", index=False)

    chemprop_out = ROOT / "results/predictions/beam_conjugates_chemprop.csv"
    run_chemprop(ROOT / "data/processed/beam_shortlist.csv", chemprop_out)

    pred = pd.read_csv(chemprop_out)[["ID", "logS", "logS_unc"]].rename(
        columns={"logS": "chemprop_logS", "logS_unc": "chemprop_var"}
    )
    shortlist = shortlist.merge(pred, on="ID", how="left")
    shortlist = shortlist.dropna(subset=["chemprop_logS"]).copy()
    shortlist["chemprop_std"] = np.sqrt(shortlist["chemprop_var"].clip(lower=0))

    # Fast properties for the precision filter
    def fast_props(smi: str) -> dict:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return {}
        return {
            "MW": float(Descriptors.MolWt(mol)),
            "cLogP": float(Crippen.MolLogP(mol)),
            "TPSA": float(rdMolDescriptors.CalcTPSA(mol)),
            "HBD": int(rdMolDescriptors.CalcNumHBD(mol)),
            "HBA": int(rdMolDescriptors.CalcNumHBA(mol)),
            "RotBonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        }

    props = pd.DataFrame([fast_props(s) for s in shortlist["SMILES"].astype(str)])
    for col in props.columns:
        shortlist[col] = props[col].values

    # Final conservative ranking
    shortlist["cp_z"] = zscore(shortlist["chemprop_logS"])
    shortlist["sur_z"] = zscore(shortlist["surrogate_score"])
    shortlist["release_z"] = zscore(
        shortlist["msa2_linkage"].map({"amide": 0.3, "ester": 0.7}) * 0.5
        + shortlist["sn38_linkage"].map({"carbonate": 0.9, "ester": 0.6, "carbamate": 0.4}) * 0.5
    )
    shortlist["consensus"] = 0.70 * shortlist["cp_z"] + 0.30 * shortlist["sur_z"]
    shortlist["disagreement"] = (shortlist["cp_z"] - shortlist["sur_z"]).abs()
    shortlist["lcb"] = (
        shortlist["consensus"]
        - 0.30 * shortlist["disagreement"]
        - 0.20 * zscore(shortlist["chemprop_std"])
        + 0.10 * shortlist["release_z"]
    )
    shortlist = shortlist.sort_values("lcb", ascending=False)
    shortlist.to_csv(ROOT / "results/metrics/beam_search_top100.csv", index=False)

    strict_mask = (
        (shortlist["msa2_linkage"] == "amide")
        & (shortlist["MW"] <= 1100)
        & (shortlist["cLogP"] <= 8.5)
        & (shortlist["TPSA"] >= 170)
        & (shortlist["HBD"] <= 8)
        & (shortlist["HBA"] <= 25)
        & (shortlist["RotBonds"] <= 30)
    )
    strict = shortlist[strict_mask].head(20).copy()
    strict.to_csv(ROOT / "results/metrics/beam_search_top20_strict.csv", index=False)

    # Report
    theoretical = len(fragments) ** args.steps * 5 * 6
    lines = [
        "# Non-enumerated beam search over a ~10^9 conjugate space",
        "",
        "## Space",
        "",
        f"- Fragments: **{len(fragments)}**",
        f"- Linker positions: **{args.steps}**",
        f"- Linker classes: 5; architectures: 6",
        f"- Theoretical space: **{theoretical:.2e}** (fragments^positions x 5 x 6).",
        "- The space is **not materialized**; only beam linkers are assembled.",
        "",
        "## Beam search",
        "",
        f"- Beam width: **{args.beam_width}** per class.",
        f"- Partial linkers evaluated: ~{args.beam_width * len(fragments) * (args.steps - 1) * 5:,} (upper bound).",
        f"- Final linkers: **{sum(len(v) for v in linkers_by_class.values()):,}**.",
        f"- Full conjugates assembled: **{len(conj):,}**.",
        f"- Chemprop scored: **{len(shortlist):,}**.",
        "",
        "## Top 20 by conservative LCB",
        "",
        "| ID | architecture | chemprop logS | surrogate | LCB |",
        "|---|---|---:|---:|---:|",
    ]
    for _, r in shortlist.head(20).iterrows():
        lines.append(
            f"| {r['ID']} | {r['architecture']} | {r['chemprop_logS']:.2f} | {r['surrogate_score']:.2f} | {r['lcb']:.2f} |"
        )
    lines += [
        "",
        "## Top 20 strict A candidates (first-batch chemistry)",
        "",
        "| ID | architecture | chemprop logS | surrogate | LCB | MW | cLogP | TPSA |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in strict.iterrows():
        lines.append(
            f"| {r['ID']} | {r['architecture']} | {r['chemprop_logS']:.2f} | {r['surrogate_score']:.2f} | {r['lcb']:.2f} | "
            f"{r['MW']:.0f} | {r['cLogP']:.2f} | {r['TPSA']:.1f} |"
        )
    lines += [
        "",
        "## What this demonstrates",
        "",
        f"- A **{theoretical:.1e}** combinatorial space was searched without enumerating it.",
        f"- Only **{len(conj):,}** full conjugates were assembled and **{len(shortlist):,}** were scored by Chemprop.",
        "- This is the same non-enumerated logic as V-SYNTHES2 (173B) and SpaceHASTEN (48B), at a smaller scale.",
        "",
        "## Caveats",
        "",
        "- Beam search is a heuristic; it does not guarantee the global optimum.",
        "- The partial-linker score is a cheap heuristic; the surrogate and Chemprop correct it at the full-conjugate stage.",
        "- The surrogate is trained on Chemprop labels, not experiments.",
        "- 4-fragment linkers are longer and may be harder to synthesize; top candidates need chemistry review.",
        "",
        "## Files",
        "",
        "- `data/processed/beam_linkers.csv`",
        "- `data/processed/beam_conjugates.csv`",
        "- `data/processed/beam_shortlist.csv`",
        "- `results/predictions/beam_conjugates_chemprop.csv`",
        "- `results/metrics/beam_search_top100.csv`",
        "- `results/metrics/beam_search_top20_strict.csv`",
    ]
    (ROOT / "reports/beam_search_billion.md").write_text("\n".join(lines), encoding="utf-8")

    print(shortlist.head(10)[["ID", "architecture", "chemprop_logS", "surrogate_score", "lcb"]].round(2).to_string(index=False))
    print(f"Elapsed: {time.time()-t0:.0f}s")
    print("Wrote reports/beam_search_billion.md")


if __name__ == "__main__":
    main()
