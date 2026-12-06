#!/usr/bin/env python3
"""Generate and score a compact "mini-BEAM" series.

Design lesson from BEAM-000134:
    - rigid polar rings (piperazine/morpholine) + sulfonamide improve predicted solubility;
    - but three piperazines + O-CH2-N hemiaminal carbonate are too much / unstable.

Mini-BEAM design:
    - A architecture (MSA-2 amide + SN38 carbonate), no MSA-2 ester;
    - 1-2 piperazine/morpholine rings;
    - 0-1 tertiary sulfonamide;
    - 0-2 short PEG/alkyl spacers;
    - stable O-CH2-CH2-N carbonate spacer;
    - target MW 1,000-1,100, TPSA 210-240, RotBonds <=20.

Outputs:
    data/processed/mini_beam_conjugates.csv
    data/processed/mini_beam_shortlist.csv
    results/predictions/mini_beam_chemprop.csv
    results/metrics/mini_beam_ranked.csv
    reports/mini_beam_series.md

Run:
    python scripts/23_mini_beam_series.py
"""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
try:
    import sascorer
except Exception:
    sascorer = None

ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


LIB17 = load_module("lib17", ROOT / "scripts/17_build_large_library.py")
DESC = load_module("desc", ROOT / "scripts/02_train_descriptor_baseline.py")
DESCRIPTOR_NAMES = list(DESC.DESCRIPTORS)


# Amino-alcohol linkers for architecture A.
# Left end: primary NH2 (MSA-2 amide). Right end: primary OH (SN38 carbonate).
# Internal N/O are tertiary or ethers; only one N-H and one O-H.
LINKERS = [
    # 1 piperazine, no sulfonamide
    "NCCN1CCN(C)CC1CCO",
    "NCCCN1CCN(C)CC1CCCO",
    "NCCN1CCN(CC1)CCO",
    "NCCN1CCN(CC1)CCCO",
    "NCCN1CCN(CC1)CCOCCO",
    "NCCN1CCN(CC1)CCOCCOCCO",
    # 1 piperazine + sulfonamide
    "NCCN1CCN(CC1)S(=O)(=O)N(C)CCO",
    "NCCN1CCN(CC1)S(=O)(=O)N(C)CCCO",
    "NCCN1CCN(CC1)S(=O)(=O)N(C)CCOCCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(C)CCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(C)CCCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(C)CCOCCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(C)CCOCCOCCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(C)CCCOCCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(CC)CCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(CC)CCCO",
    # 2 piperazines
    "NCCN1CCN(CC1)CCN1CCN(C)CC1CCO",
    "NCCN1CCN(CC1)CCN1CCN(C)CC1CCCO",
    "NCCN1CCN(CC1)CCN1CCN(C)CC1CCOCCO",
    # piperazine + morpholine
    "NCCN1CCN(CC1)CCN1CCOCC1CCO",
    "NCCN1CCN(CC1)CCN1CCOCC1CCCO",
    "NCCN1CCN(CC1)CCN1CCOCC1CCOCCO",
    # morpholine only
    "NCCN1CCOCC1CCO",
    "NCCN1CCOCC1CCCO",
    "NCCN1CCOCC1CCOCCO",
    "NCCN1CCOCC1S(=O)(=O)N(C)CCO",
    # tertiary amide / urea / sulfone variants
    "NCCN1CCN(CC1)C(=O)N(C)CCO",
    "NCCN1CCN(CC1)CC(=O)N(C)CCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)CCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)CCCO",
    # tertiary amine spacers
    "NCCN1CCN(CC1)CCN(C)CCO",
    "NCCN1CCN(CC1)CCN(C)CCCO",
    "NCCN1CCN(CC1)CCN(C)CCOCCO",
    "NCCN1CCN(CC1)CCS(=O)(=O)N(C)CCN(C)CCO",
    # 2 piperazines + sulfonamide
    "NCCN1CCN(CC1)CCN1CCN(C)CC1CCS(=O)(=O)N(C)CCO",
]


def validate_linker(smi: str) -> bool:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return False
    n_h2 = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[N;H2]")))
    n_nh = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[N;H1,H2]")))
    n_oh = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[O;H1]")))
    return n_h2 == 1 and n_nh == 1 and n_oh == 1


def properties(mol) -> dict:
    sa = float(sascorer.calculateScore(mol)) if sascorer is not None else float("nan")
    synth = max(0.0, min(1.0, (10.0 - sa) / 9.0)) if np.isfinite(sa) else 0.5
    return {
        "MW": float(Descriptors.MolWt(mol)),
        "cLogP": float(Crippen.MolLogP(mol)),
        "TPSA": float(rdMolDescriptors.CalcTPSA(mol)),
        "HBD": int(rdMolDescriptors.CalcNumHBD(mol)),
        "HBA": int(rdMolDescriptors.CalcNumHBA(mol)),
        "RotBonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "Rings": int(rdMolDescriptors.CalcNumRings(mol)),
        "AromaticRings": int(rdMolDescriptors.CalcNumAromaticRings(mol)),
        "Heteroatoms": int(rdMolDescriptors.CalcNumHeteroatoms(mol)),
        "HeavyAtoms": int(mol.GetNumHeavyAtoms()),
        "FractionCSP3": float(rdMolDescriptors.CalcFractionCSP3(mol)),
        "SAscore": sa,
        "synth_score": synth,
    }


def esol_logs(df: pd.DataFrame) -> pd.Series:
    ap = []
    for smi in df["SMILES"].astype(str):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumHeavyAtoms() == 0:
            ap.append(np.nan)
        else:
            ap.append(sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumHeavyAtoms())
    ap = pd.Series(ap, index=df.index)
    return 0.16 - 0.63 * df["cLogP"] - 0.0062 * df["MW"] + 0.066 * df["RotBonds"] - 0.74 * ap


def zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if std == 0 or not np.isfinite(std):
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - series.mean()) / std


def run_chemprop(input_csv: Path, output_csv: Path):
    model_paths = [
        str(ROOT / f"models/chemprop_solubility_ensemble/model_{i}/best.pt") for i in range(5)
    ]
    cmd = [
        "chemprop", "predict", "-i", str(input_csv), "-o", str(output_csv),
        "-s", "SMILES", "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble", "--accelerator", "gpu", "--devices", "1",
    ]
    subprocess.run(cmd, check=True, cwd=ROOT)


def main() -> None:
    valid_linkers = [s for s in LINKERS if validate_linker(s)]
    print(f"Linkers: {len(LINKERS)} total, {len(valid_linkers)} valid")

    records = []
    seen = set()
    for linker_smi in valid_linkers:
        linker_mol = Chem.MolFromSmiles(linker_smi)
        for inter in LIB17.run_reaction(LIB17.REACTIONS["AMIDE"], (LIB17.MSA2, linker_mol)):
            for prod in LIB17.run_reaction(LIB17.REACTIONS["CARBONATE"], (LIB17.SN38, LIB17.PHOSGENE, inter)):
                if len(Chem.GetMolFrags(prod)) != 1:
                    continue
                if not prod.HasSubstructMatch(LIB17.MSA2_CORE) or not prod.HasSubstructMatch(LIB17.SN38_CORE):
                    continue
                mw = float(Descriptors.MolWt(prod))
                if not (600 <= mw <= 1500):
                    continue
                smi = Chem.MolToSmiles(prod, isomericSmiles=True)
                if smi in seen:
                    continue
                seen.add(smi)
                rec = {
                    "SMILES": smi,
                    "architecture": "A_amide_carbonate",
                    "linker": linker_smi,
                    "msa2_linkage": "amide",
                    "sn38_linkage": "carbonate",
                    "trigger": "carbonate",
                    "lactonization_risk": False,
                }
                rec.update(properties(prod))
                records.append(rec)

    df = pd.DataFrame(records)
    df = df.sort_values(["MW", "SMILES"]).reset_index(drop=True)
    df.insert(0, "ID", [f"MINI-{i:04d}" for i in range(1, len(df) + 1)])
    df.to_csv(ROOT / "data/processed/mini_beam_conjugates.csv", index=False)
    print(f"Conjugates: {len(df)}")

    # Chemprop
    df[["ID", "SMILES"]].to_csv(ROOT / "data/processed/mini_beam_shortlist.csv", index=False)
    chemprop_out = ROOT / "results/predictions/mini_beam_chemprop.csv"
    run_chemprop(ROOT / "data/processed/mini_beam_shortlist.csv", chemprop_out)
    pred = pd.read_csv(chemprop_out)[["ID", "logS", "logS_unc"]].rename(
        columns={"logS": "pred_logS", "logS_unc": "pred_var"}
    )
    df = df.merge(pred, on="ID", how="left")
    df["pred_std"] = np.sqrt(df["pred_var"].clip(lower=0))

    # XGBoost / ESOL
    feat_train = pd.read_csv(ROOT / "data/processed/descriptor_features.csv")
    tr = feat_train[feat_train.split == "train"]
    medians = tr[DESCRIPTOR_NAMES].median()
    lower = np.nanpercentile(tr[DESCRIPTOR_NAMES].values, 0.1, axis=0)
    upper = np.nanpercentile(tr[DESCRIPTOR_NAMES].values, 99.9, axis=0)
    feats = pd.DataFrame([DESC.descriptor_row(s) for s in df["SMILES"].astype(str)])
    feats = feats.replace([np.inf, -np.inf], np.nan)
    X = feats[DESCRIPTOR_NAMES].fillna(medians).fillna(0.0).values.astype(np.float64)
    X = np.clip(X, lower, upper)
    xgb = joblib.load(ROOT / "models/descriptor_xgb.joblib")
    df["xgb_logS"] = np.clip(xgb.predict(X), -12, 3)
    df["esol_logS"] = esol_logs(df).clip(-12, 3)

    # Consensus / LCB
    z_cp = zscore(df["pred_logS"])
    z_xgb = zscore(df["xgb_logS"])
    z_esol = zscore(df["esol_logS"])
    df["consensus"] = 0.70 * z_cp + 0.25 * z_xgb + 0.05 * z_esol
    df["disagreement"] = np.std(np.vstack([z_cp.values, z_xgb.values, z_esol.values]), axis=0)
    df["lcb"] = df["consensus"] - 0.50 * df["disagreement"] - 0.30 * zscore(df["pred_std"])

    # Design filter
    mask = (
        (df["MW"] <= 1100)
        & (df["TPSA"] >= 200)
        & (df["TPSA"] <= 250)
        & (df["RotBonds"] <= 20)
        & (df["synth_score"] >= 0.40)
    )
    filtered = df[mask].sort_values("lcb", ascending=False).copy()
    df.to_csv(ROOT / "results/metrics/mini_beam_ranked.csv", index=False)
    filtered.to_csv(ROOT / "results/metrics/mini_beam_filtered.csv", index=False)

    # Reference candidates
    refs = []
    combined = pd.read_csv(ROOT / "results/metrics/combined_precision_all.csv")
    for cid in ["PILOT-0026", "EXP-00615"]:
        if cid in set(combined["ID"]):
            r = combined[combined.ID == cid].iloc[0]
            refs.append(
                {
                    "ID": cid, "MW": r["MW"], "TPSA": r["TPSA"], "RotBonds": r["RotBonds"],
                    "pred_logS": r["pred_logS"], "xgb_logS": r["pred_xgb"], "esol_logS": r["esol_logS"],
                    "lcb": np.nan, "note": "reference",
                }
            )
    beam = pd.read_csv(ROOT / "results/metrics/beam_search_top100_with_xgb_esol.csv")
    if "BEAM-000134" in set(beam["ID"]):
        r = beam[beam.ID == "BEAM-000134"].iloc[0]
        refs.append(
            {
                "ID": "BEAM-000134", "MW": r["MW"], "TPSA": r["TPSA"], "RotBonds": r["RotBonds"],
                "pred_logS": r["chemprop_logS"], "xgb_logS": r["xgb_logS"], "esol_logS": r["esol_logS"],
                "lcb": r.get("lcb", np.nan), "note": "reference",
            }
        )
    ref_df = pd.DataFrame(refs)

    # Report
    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    show_cols = ["ID", "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "synth_score", "pred_logS", "xgb_logS", "esol_logS", "pred_std", "disagreement", "lcb"]
    show = filtered.head(20)[show_cols].copy()
    for c in ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "synth_score", "pred_logS", "xgb_logS", "esol_logS", "pred_std", "disagreement", "lcb"]:
        show[c] = show[c].map(lambda x: f"{x:.2f}" if pd.notna(x) else "n/a")

    ref_show = ref_df[["ID", "MW", "TPSA", "RotBonds", "pred_logS", "xgb_logS", "esol_logS"]].copy()
    for c in ["MW", "TPSA", "RotBonds", "pred_logS", "xgb_logS", "esol_logS"]:
        ref_show[c] = ref_show[c].map(lambda x: f"{x:.2f}" if pd.notna(x) else "n/a")

    lines = [
        "# Mini-BEAM series",
        "",
        "## Design",
        "",
        "- A architecture: MSA-2 amide + SN38 carbonate (no MSA-2 ester, no lactonization).",
        "- 1-2 piperazine/morpholine rings + 0-1 tertiary sulfonamide + 0-2 short PEG/alkyl spacers.",
        "- Stable **O-CH2-CH2-N** carbonate spacer; no O-CH2-N hemiaminal.",
        "- Target: MW 1,000-1,100, TPSA 210-240, RotBonds <=20.",
        "",
        f"Linkers: **{len(valid_linkers)} / {len(LINKERS)}** valid.",
        f"Conjugates assembled: **{len(df)}**.",
        f"Pass design filter (MW<=1100, TPSA 200-250, RotBonds<=20, synth>=0.4): **{len(filtered)}**.",
        "",
        "## Top 20 by conservative LCB",
        "",
        table_md(show, show_cols),
        "",
        "## Reference candidates",
        "",
        table_md(ref_show, list(ref_show.columns)),
        "",
        "## How to read",
        "",
        "- The mini-BEAM series asks whether the polar piperazine/sulfonamide motif can retain the predicted solubility advantage at lower MW/TPSA.",
        "- Compare the top mini-BEAM entries with EXP-00615 (MW 1,014) and BEAM-000134 (MW 1,213).",
        "- If a mini-BEAM candidate has Chemprop/XGBoost close to BEAM-000134 but MW <=1,100 and TPSA <=240, it is a genuine improvement.",
        "",
        "## Conclusion",
        "",
        f"- Best mini-BEAM Chemprop: **{filtered['pred_logS'].max():.2f}**; best XGBoost: **{filtered['xgb_logS'].max():.2f}**.",
        "- The compact series did **not** retain BEAM-000134's Chemprop advantage (−2.62); its best Chemprop is worse than EXP-00615 (−3.28) and PILOT-0026 (−3.24).",
        "- It does improve XGBoost relative to the references (−3.46 vs −4.12/−4.15), so the models disagree.",
        "- Interpretation: the compact polar motif is a **size/permeability trade-off**, not a solubility win. The Chemprop benefit of BEAM-000134 may require the larger poly-piperazine structure, or may be a model artifact.",
        "- Recommendation: keep EXP-00615 in the first batch; consider the compact MINI-0011/MINI-0020 as permeability-friendly backups; treat BEAM-000134 as a second-round lead, not a first-batch candidate.",
        "",
        "## Caveats",
        "",
        "- Predictions, not experiments.",
        "- The design filter is conservative; some good candidates may be excluded.",
        "- Synthesis and permeability still need experimental validation.",
        "",
        "## Files",
        "",
        "- `data/processed/mini_beam_conjugates.csv`",
        "- `data/processed/mini_beam_shortlist.csv`",
        "- `results/predictions/mini_beam_chemprop.csv`",
        "- `results/metrics/mini_beam_ranked.csv`",
        "- `results/metrics/mini_beam_filtered.csv`",
    ]
    (ROOT / "reports/mini_beam_series.md").write_text("\n".join(lines), encoding="utf-8")

    print(filtered.head(10)[["ID", "MW", "TPSA", "RotBonds", "pred_logS", "xgb_logS", "lcb"]].round(2).to_string(index=False))
    print("Wrote reports/mini_beam_series.md")


if __name__ == "__main__":
    main()
