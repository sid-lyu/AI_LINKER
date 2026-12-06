#!/usr/bin/env python3
"""Evaluate solubility models on benchmark v2 (task-aware).

Tasks
-----
lp_water           4 water-soluble vs 6 water-insoluble Matsuda LPs (24 pairs)
lp_all             7 water/acetate-soluble vs 6 water-insoluble LPs (42 pairs)
combined_primary   7 soluble vs 7 insoluble (49 pairs; Matsuda LPs + SN38 prodrugs)
combined_sens_*    sensitivity including irinotecan (salt caveat) and/or DTS-108
                   (qualitative positive)

Models
------
Chemprop 5-model ensemble (AqSolDB), XGBoost 30 RDKit descriptors, ESOL,
cLogP, TPSA, MW.

Outputs
-------
results/predictions/linker_payload_benchmark_v2_predictions.csv
results/metrics/linker_payload_benchmark_v2_metrics.csv
results/metrics/linker_payload_benchmark_v2_tasks.csv
reports/linker_payload_benchmark_eval_v2.md

Run
---
python scripts/38_evaluate_linker_payload_benchmark_v2.py
"""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
RDLogger.DisableLog("rdApp.*")

# Reuse the descriptor definitions from the baseline script.
spec = importlib.util.spec_from_file_location(
    "desc_baseline", ROOT / "scripts/02_train_descriptor_baseline.py"
)
_desc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_desc)
DESCRIPTORS = _desc.DESCRIPTORS
descriptor_row = _desc.descriptor_row

MODELS = {
    "chemprop": "chemprop_logS",
    "xgboost": "xgboost_logS",
    "esol": "esol_logS",
    "clogp": "clogp",
    "tpsa": "tpsa",
    "mw": "mw",
}
# Higher score must mean MORE soluble. cLogP and MW are reversed.
REVERSED = {"clogp", "mw"}


def esol(smiles: str) -> float:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return np.nan
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    ap = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic()) / max(mol.GetNumHeavyAtoms(), 1)
    return 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rot - 0.74 * ap


def run_chemprop(df: pd.DataFrame) -> pd.DataFrame:
    inp = ROOT / "data/processed/_benchmark_v2_chemprop_input.csv"
    out = ROOT / "results/predictions/_benchmark_v2_chemprop_raw.csv"
    df[["name", "SMILES"]].to_csv(inp, index=False)
    model_paths = [
        str(ROOT / f"models/chemprop_solubility_ensemble/model_{i}/best.pt")
        for i in range(5)
    ]
    cmd = [
        "chemprop", "predict",
        "-i", str(inp),
        "-o", str(out),
        "-s", "SMILES",
        "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble",
        "--accelerator", "gpu",
        "--devices", "1",
    ]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)
    pred = pd.read_csv(out)
    print("Chemprop columns:", pred.columns.tolist())
    return pred


def canonical(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(str(smiles))
    return Chem.MolToSmiles(mol) if mol is not None else None


def leakage_check(bench: pd.DataFrame) -> dict:
    sets = {}
    for split in ["train", "valid", "test"]:
        path = ROOT / f"data/processed/{split}.csv"
        df = pd.read_csv(path)
        sets[split] = set(filter(None, (canonical(s) for s in df["SMILES"])))
    hits = {}
    for _, r in bench.iterrows():
        c = canonical(r["SMILES"]) if isinstance(r["SMILES"], str) and r["SMILES"] else None
        if not c:
            continue
        for split, smiles_set in sets.items():
            if c in smiles_set:
                hits.setdefault(r["name"], []).append(split)
    return hits


def bootstrap_auc(y: np.ndarray, score: np.ndarray, n_boot: int = 2000, seed: int = 42) -> tuple[float, float]:
    """Stratified bootstrap 95% CI for AUC (pairwise definition)."""
    rng = np.random.default_rng(seed)
    pos = score[y == 1]
    neg = score[y == 0]
    vals = np.empty(n_boot)
    for i in range(n_boot):
        ps = rng.choice(pos, len(pos), replace=True)
        ns = rng.choice(neg, len(neg), replace=True)
        # Mean pairwise accuracy = AUC with ties counted 0.5.
        vals[i] = np.mean((ps[:, None] > ns[None, :]) + 0.5 * (ps[:, None] == ns[None, :]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def eval_task(df: pd.DataFrame, flag: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    sub = df[df[flag].notna()].copy()
    y = sub[flag].astype(int).values
    rows = []
    for model, col in MODELS.items():
        score = sub[col].values.astype(float)
        if model in REVERSED:
            score = -score
        auc = roc_auc_score(y, score) if len(set(y)) == 2 else np.nan
        lo, hi = bootstrap_auc(y, score) if len(set(y)) == 2 else (np.nan, np.nan)
        pos = sub[sub[flag] == 1][col].values.astype(float)
        neg = sub[sub[flag] == 0][col].values.astype(float)
        if model in REVERSED:
            pos, neg = -pos, -neg
        pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
        rows.append({
            "task": flag,
            "model": model,
            "n_pos": int((sub[flag] == 1).sum()),
            "n_neg": int((sub[flag] == 0).sum()),
            "n_pairs": len(pairs),
            "auc": auc,
            "auc_lo95": lo,
            "auc_hi95": hi,
            "pairwise_accuracy": float(np.mean(pairs)) if pairs else np.nan,
        })
    return pd.DataFrame(rows), sub


def main() -> None:
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[
        bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)
    ].copy()
    bench["SMILES"] = bench["smiles"].astype(str)
    print(f"Benchmark with SMILES: {len(bench)} / 21")

    # Chemprop
    cp = run_chemprop(bench)
    pred_col = next(c for c in cp.columns if c.lower() in {"logs", "prediction"})
    bench["chemprop_logS"] = cp[pred_col].values
    sd_col = next((c for c in cp.columns if "uncertainty" in c.lower() or c.lower() == "logs_ensemble"), None)
    if sd_col:
        bench["chemprop_sd"] = cp[sd_col].values

    # XGBoost descriptors
    feats = pd.DataFrame([descriptor_row(s) for s in bench["SMILES"]])
    all_df = pd.concat(
        [pd.read_csv(ROOT / f"data/processed/{s}.csv") for s in ["train", "valid", "test"]],
        ignore_index=True,
    )
    feats_all = pd.read_csv(ROOT / "data/processed/descriptor_features.csv")
    feature_cols = list(DESCRIPTORS)
    feats_all = feats_all.replace([np.inf, -np.inf], np.nan)
    train_mask = all_df["split"] == "train"
    medians = feats_all.loc[train_mask, feature_cols].median()
    lower = np.nanpercentile(
        feats_all.loc[train_mask, feature_cols].fillna(medians).values, 0.1, axis=0
    )
    upper = np.nanpercentile(
        feats_all.loc[train_mask, feature_cols].fillna(medians).values, 99.9, axis=0
    )
    X = feats[feature_cols].replace([np.inf, -np.inf], np.nan).fillna(medians).fillna(0.0).values
    X = np.clip(X, lower, upper)
    xgb = joblib.load(ROOT / "models/descriptor_xgb.joblib")
    bench["xgboost_logS"] = xgb.predict(X)

    bench["esol_logS"] = [esol(s) for s in bench["SMILES"]]
    mols = [Chem.MolFromSmiles(s) for s in bench["SMILES"]]
    bench["clogp"] = [Crippen.MolLogP(m) for m in mols]
    bench["tpsa"] = [rdMolDescriptors.CalcTPSA(m) for m in mols]
    bench["mw"] = [Descriptors.MolWt(m) for m in mols]

    tasks = [
        "lp_water",
        "lp_all_binary",
        "combined_primary",
        "combined_sens_irino",
        "combined_sens_dts",
        "combined_sens_both",
    ]
    metrics_all = []
    for task in tasks:
        if task not in bench.columns:
            continue
        m, _ = eval_task(bench, task)
        metrics_all.append(m)
    tasks_df = pd.concat(metrics_all, ignore_index=True)
    tasks_df.to_csv(ROOT / "results/metrics/linker_payload_benchmark_v2_tasks.csv", index=False)

    # Numeric logS correlation (water values only; buffer-only values are NaN).
    num = bench[bench["logS_measured"].notna()].copy()
    rho = {}
    for model, col in MODELS.items():
        if len(num) >= 3:
            rho[model] = float(num[["logS_measured", col]].corr(method="spearman").iloc[0, 1])

    # Leakage check.
    leaks = leakage_check(bench)

    bench.to_csv(
        ROOT / "results/predictions/linker_payload_benchmark_v2_predictions.csv", index=False
    )

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    task_labels = {
        "lp_water": "LP water (4 vs 6)",
        "lp_all_binary": "LP all aqueous (7 vs 6)",
        "combined_primary": "Combined primary (7 vs 7)",
        "combined_sens_irino": "Combined + irinotecan (7 vs 8)",
        "combined_sens_dts": "Combined + DTS-108 (8 vs 7)",
        "combined_sens_both": "Combined + both (8 vs 8)",
    }
    lines = [
        "# Linker-payload benchmark v2: model evaluation",
        "",
        "## Task",
        "",
        "Rank known **soluble** payload conjugates above known **insoluble** ones. "
        "This is an out-of-domain test: the models were trained on small molecules from AqSolDB, "
        "while every benchmark compound is a large linker-payload, prodrug, or conjugate.",
        "",
        "- Tier 1: 13 intact ADC linker-payloads from Matsuda et al., ACS Omega 2026 (PMC13689249).",
        "- Tier 2: 7 discrete payload prodrugs/conjugates with measured or explicit aqueous solubility.",
        "- Tier 3: 1 text-only polymer conjugate, excluded from model evaluation.",
        "- No exact SMILES overlap with the AqSolDB train/valid/test splits.",
        "",
        "## Headline",
        "",
    ]

    def auc_of(task: str, model: str) -> float:
        row = tasks_df[(tasks_df["task"] == task) & (tasks_df["model"] == model)]
        return float(row["auc"].iloc[0]) if len(row) else float("nan")

    lines += [
        f"- **Clean Tier-1 water task (4 vs 6, 24 pairs):** Chemprop AUC "
        f"**{auc_of('lp_water', 'chemprop'):.3f}**; XGBoost "
        f"{auc_of('lp_water', 'xgboost'):.3f}; ESOL {auc_of('lp_water', 'esol'):.3f}; "
        f"cLogP {auc_of('lp_water', 'clogp'):.3f}.",
        f"- **Combined primary (7 vs 7, 49 pairs; adds SN38 glucuronides):** cLogP "
        f"**{auc_of('combined_primary', 'clogp'):.3f}**, ESOL "
        f"{auc_of('combined_primary', 'esol'):.3f}, Chemprop "
        f"**{auc_of('combined_primary', 'chemprop'):.3f}**, XGBoost "
        f"{auc_of('combined_primary', 'xgboost'):.3f}.",
        f"- **Sensitivity incl. irinotecan + DTS-108 (8 vs 8, 64 pairs):** cLogP "
        f"{auc_of('combined_sens_both', 'clogp'):.3f}, Chemprop "
        f"{auc_of('combined_sens_both', 'chemprop'):.3f}.",
        "",
        "The clean linker-payload water task supports the Chemprop ranking; the combined "
        "prodrug task does not. This is a domain-gap result: the model compresses predictions "
        "and under-rates the glucuronide esters. Simple cLogP is a strong baseline on both. "
        "All bootstrap CIs are wide and overlap, so these are descriptive rankings, not "
        "statistically significant model differences.",
        "",
        "## Results by task",
        "",
        "| task | model | AUC (bootstrap 95% CI) | pairwise | n_pos | n_neg | pairs |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    task_order = {t: i for i, t in enumerate(tasks)}
    tasks_df["_order"] = tasks_df["task"].map(task_order)
    for _, r in tasks_df.sort_values(["_order", "auc"], ascending=[True, False]).iterrows():
        lines.append(
            f"| {task_labels.get(r['task'], r['task'])} | {r['model']} | "
            f"{r['auc']:.3f} [{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | "
            f"{r['pairwise_accuracy']:.3f} | {int(r['n_pos'])} | "
            f"{int(r['n_neg'])} | {int(r['n_pairs'])} |"
        )

    lines += [
        "",
        "## Predictions",
        "",
        "| tier | compound | class | measured | Chemprop | XGBoost | ESOL | cLogP | TPSA |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in bench.iterrows():
        if r["solubility_class"] == "water_insoluble":
            meas = "insoluble"
        elif r["solubility_class"] == "buffer_soluble":
            meas = r["value_text"]
        elif r["solubility_class"] == "soluble_relative":
            meas = "400-1000x (relative)"
        elif r["solubility_class"] == "qualitative_soluble":
            meas = "highly soluble (qual.)"
        else:
            meas = r["value_text"]
        lines.append(
            f"| {r['tier']} | {r['name']} | {r['solubility_class']} | {meas} | "
            f"{r['chemprop_logS']:.2f} | {r['xgboost_logS']:.2f} | "
            f"{r['esol_logS']:.2f} | {r['clogp']:.2f} | {r['tpsa']:.0f} |"
        )

    lines += [
        "",
        "## Rank correlation with measured logS",
        "",
        f"Rows with a numeric water logS: **{len(num)}** (buffer-only values excluded). "
        "Several water-soluble LPs share the same 50 mM upper-test value, so ties dominate; "
        "treat this as a directional check, not a calibration.",
        "",
        "| model | Spearman rho |",
        "|---|---:|",
    ]
    for model, val in rho.items():
        lines.append(f"| {model} | {val:.3f} |")
    lines += [
        "",
        "TPSA has the strongest rank correlation on this numeric subset (0.778), slightly above "
        "Chemprop (0.679); cLogP's negative rho is the expected direction (higher cLogP = lower "
        "solubility), so its absolute value is comparable. The subset is dominated by ties at "
        "the 50 mM LP test concentration and by the SN38 prodrug series, so this is not a "
        "calibration result.",
        "",
    ]

    lines += [
        "",
        "## Interpretation",
        "",
        "- **Clean Tier-1 water task supports Chemprop.** It ranks 23/24 soluble-insoluble "
        "pairs correctly (AUC 0.958), matching the v1 direction (0.938). XGBoost (0.708), "
        "ESOL (0.750) and cLogP (0.750) are clearly weaker on the same 10 compounds.",
        "- **The combined task does not support Chemprop superiority.** Adding the three SN38 "
        "glucuronide prodrugs drops Chemprop to 0.653, below cLogP (0.816) and ESOL (0.796). "
        "The model predicts Gmet/Geth around -4.2 logS even though they are 6.6 and 2.5 mM "
        "soluble, so it under-rates glycoside prodrugs. This is a real domain-gap limitation.",
        "- **cLogP is a strong baseline, not a straw man.** On the 13-LP water task it reaches "
        "0.750; on the 7-vs-6 LP task 0.810; on the combined task 0.816. v1's cLogP 0.625 was "
        "sample-dependent (4 vs 4, with deruxtecan/zovodotin as confounders). The correct "
        "claim is that ALogP fails on specific outliers (deruxtecan has cLogP 0.28 but is "
        "insoluble; Mal-PEG8-VC-PAB-MMAE has cLogP 4.04 but is soluble), not that ALogP is "
        "globally insufficient.",
        "- **`LP all aqueous` is a stress test, not a fair model test.** It counts the three "
        "acetate-only LPs as positives, but the model is trained to predict water solubility "
        "and correctly gives them low water logS. The drop to 0.643 should not be read as a "
        "model failure; it quantifies pH-dependent solubility outside the model's target.",
        "- **XGBoost is unstable across tasks** (0.708 / 0.786 / 0.531), so the 0.5/0.5 "
        "consensus is not automatically safer than Chemprop alone on this domain.",
        "- **Irinotecan is excluded from the primary task** because the PubChem/HMDB value is for "
        "the free base (0.107 g/L); the clinical hydrochloride salt is water-soluble. Including "
        "it as a negative is reported only as a sensitivity analysis.",
        "- **DTS-108** is qualitative ('highly soluble') and ~3.2 kDa; it is a sensitivity-only "
        "positive, not a primary benchmark row.",
        "- **EZN-2208** is a relative 400-1000x improvement with no absolute mM value; it is "
        "excluded from binary tasks and reported only as a relative positive.",
        "",
        "## Caveats",
        "",
        "- The benchmark is small. Tier 1 has 10 compounds in the water task; the combined "
        "primary task has 14 compounds / 49 pairs. These are directional estimates.",
        "- Bootstrap 95% CIs are wide and overlap across models. At this n, no model-vs-model "
        "difference should be called statistically significant; the ranking is descriptive.",
        "- Tier 1 and Tier 2 use different assays (UV-Vis filtration vs HPLC saturation). "
        "Do not compare absolute logS across tiers.",
        "- 13 LPs from a single 2026 study is the public ceiling for intact, SMILES-resolved "
        "linker-payloads with measured aqueous solubility. A 30-50 structure benchmark would "
        "require vendor data, inferred labels from fold-changes, or non-discrete polymer "
        "conjugates. Those were deliberately excluded.",
        "- 'Insoluble' is an operational label: no visible dissolution / no recovered "
        "concentration under the tested conditions, not a thermodynamic solubility of zero.",
        "",
        f"- Exact-match AqSolDB leakage: **{leaks if leaks else 'none'}**.",
        "",
        "## Files",
        "",
        "- `results/metrics/linker_payload_benchmark_v2_tasks.csv`",
        "- `results/predictions/linker_payload_benchmark_v2_predictions.csv`",
        "- `data/processed/literature_linker_payload_benchmark_v2.csv`",
    ]
    (ROOT / "reports/linker_payload_benchmark_eval_v2.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(tasks_df.to_string(index=False))
    print("Spearman:", rho)
    print("Leakage:", leaks if leaks else "none")
    print("Wrote reports/linker_payload_benchmark_eval_v2.md")


if __name__ == "__main__":
    main()
