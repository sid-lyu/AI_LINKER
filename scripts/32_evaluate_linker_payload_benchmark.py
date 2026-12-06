#!/usr/bin/env python3
"""DEPRECATED — use scripts/38_evaluate_linker_payload_benchmark_v2.py.

The v1 benchmark contains a wrong CID for MC-beta-glucuronide-MMAE and a
misattributed Val-Cit-PABC-SN38 row. Keep for audit only.

Evaluate solubility models on the literature linker-payload benchmark.

The benchmark has known soluble and insoluble linker-payloads. A model trained
on small molecules may or may not rank them correctly; this is a direct test of
whether the model has learned the linker hydrophilicity prior.

Models compared
---------------
- Chemprop 5-model ensemble (AqSolDB)
- XGBoost 30 RDKit descriptors (AqSolDB)
- ESOL (Delaney)
- cLogP alone
- TPSA alone
- MW alone

Outputs
-------
results/predictions/linker_payload_benchmark_predictions.csv
results/metrics/linker_payload_benchmark_metrics.csv
reports/linker_payload_benchmark_eval.md

Run
---
python scripts/32_evaluate_linker_payload_benchmark.py
"""

from __future__ import annotations

import subprocess
import sys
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
import importlib.util

spec = importlib.util.spec_from_file_location(
    "desc_baseline", ROOT / "scripts/02_train_descriptor_baseline.py"
)
_desc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_desc)
DESCRIPTORS = _desc.DESCRIPTORS
descriptor_row = _desc.descriptor_row


def esol(smiles: str) -> float:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return np.nan
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    # Delaney's aromatic proportion: aromatic atoms / heavy atoms.
    ap = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic()) / max(mol.GetNumHeavyAtoms(), 1)
    return 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rot - 0.74 * ap


def run_chemprop(df: pd.DataFrame) -> pd.DataFrame:
    inp = ROOT / "data/processed/_benchmark_chemprop_input.csv"
    out = ROOT / "results/predictions/_benchmark_chemprop_raw.csv"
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


def main() -> None:
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark.csv")
    bench = bench[
        bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)
    ].copy()
    bench["SMILES"] = bench["smiles"].astype(str)
    print(f"Benchmark with SMILES: {len(bench)}")

    # Chemprop
    cp = run_chemprop(bench)
    # Chemprop 2.x output: 'logS' prediction + uncertainty columns.
    pred_col = next(c for c in cp.columns if c.lower() in {"logs", "prediction", "logS".lower()})
    cp_pred = cp[pred_col].values
    bench["chemprop_logS"] = cp_pred
    if "logS_ensemble" in cp.columns:
        bench["chemprop_sd"] = cp["logS_ensemble"].values

    # XGBoost descriptors
    feat_rows = [descriptor_row(s) for s in bench["SMILES"]]
    feats = pd.DataFrame(feat_rows)
    train = pd.read_csv(ROOT / "data/processed/train.csv")
    feat_path = ROOT / "data/processed/descriptor_features.csv"
    all_df = pd.concat(
        [pd.read_csv(ROOT / f"data/processed/{s}.csv") for s in ["train", "valid", "test"]],
        ignore_index=True,
    )
    feats_all = pd.read_csv(feat_path)
    feature_cols = list(DESCRIPTORS)
    feats_all = feats_all.replace([np.inf, -np.inf], np.nan)
    medians = feats_all.loc[all_df["split"] == "train", feature_cols].median()
    lower = np.nanpercentile(
        feats_all.loc[all_df["split"] == "train", feature_cols].fillna(medians).values,
        0.1,
        axis=0,
    )
    upper = np.nanpercentile(
        feats_all.loc[all_df["split"] == "train", feature_cols].fillna(medians).values,
        99.9,
        axis=0,
    )
    X = feats[feature_cols].replace([np.inf, -np.inf], np.nan).fillna(medians).fillna(0.0).values
    X = np.clip(X, lower, upper)
    xgb = joblib.load(ROOT / "models/descriptor_xgb.joblib")
    bench["xgboost_logS"] = xgb.predict(X)
    bench["esol_logS"] = [esol(s) for s in bench["SMILES"]]
    bench["clogp"] = [Crippen.MolLogP(Chem.MolFromSmiles(s)) for s in bench["SMILES"]]
    bench["tpsa"] = [rdMolDescriptors.CalcTPSA(Chem.MolFromSmiles(s)) for s in bench["SMILES"]]
    bench["mw"] = [Descriptors.MolWt(Chem.MolFromSmiles(s)) for s in bench["SMILES"]]

    # Primary binary task: soluble (1) vs insoluble (0). Conditional excluded.
    primary = bench[bench["label"].isin(["soluble", "insoluble"])].copy()
    y = (primary["label"] == "soluble").astype(int).values
    models = {
        "chemprop": "chemprop_logS",
        "xgboost": "xgboost_logS",
        "esol": "esol_logS",
        "clogp": "clogp",
        "tpsa": "tpsa",
        "mw": "mw",
    }
    rows = []
    for name, col in models.items():
        score = primary[col].values.astype(float)
        # For cLogP and MW, higher means less soluble; flip so higher = more soluble.
        if name in {"clogp", "mw"}:
            score = -score
        auc = roc_auc_score(y, score) if len(set(y)) == 2 else np.nan
        # Pairwise accuracy over all soluble/insoluble pairs.
        sol = primary[primary["label"] == "soluble"][col].values.astype(float)
        ins = primary[primary["label"] == "insoluble"][col].values.astype(float)
        if name in {"clogp", "mw"}:
            sol, ins = -sol, -ins
        pairs = [(a > b) + 0.5 * (a == b) for a in sol for b in ins]
        rows.append({
            "model": name,
            "n_soluble": int((primary["label"] == "soluble").sum()),
            "n_insoluble": int((primary["label"] == "insoluble").sum()),
            "auc": auc,
            "pairwise_accuracy": float(np.mean(pairs)) if pairs else np.nan,
        })
    metrics = pd.DataFrame(rows).sort_values("auc", ascending=False)
    metrics.to_csv(ROOT / "results/metrics/linker_payload_benchmark_metrics.csv", index=False)
    bench.to_csv(ROOT / "results/predictions/linker_payload_benchmark_predictions.csv", index=False)

    # Numeric sanity check on the soluble subset (measured logS vs predicted).
    num = bench[(bench["label"] == "soluble") & bench["logS_measured"].notna()].copy()
    num_rho = {}
    for name, col in models.items():
        if len(num) >= 3:
            num_rho[name] = float(num[["logS_measured", col]].corr(method="spearman").iloc[0, 1])

    lines = [
        "# Linker-payload benchmark: model evaluation",
        "",
        "## Task",
        "",
        "Rank known **soluble** linker-payloads above known **insoluble** ones. "
        "This is a hard out-of-domain test: all compounds are large linker-payloads, "
        "while the models were trained on small molecules.",
        "",
        f"- Soluble: {(primary['label'] == 'soluble').sum()}; insoluble: {(primary['label'] == 'insoluble').sum()}",
        f"- Pairs: {(primary['label'] == 'soluble').sum() * (primary['label'] == 'insoluble').sum()}",
        "",
        "## Results",
        "",
        "| model | AUC | pairwise accuracy |",
        "|---|---:|---:|",
    ]
    for _, r in metrics.iterrows():
        lines.append(f"| {r['model']} | {r['auc']:.3f} | {r['pairwise_accuracy']:.3f} |")
    lines += [
        "",
        "## Predictions",
        "",
        "| compound | label | measured | Chemprop | XGBoost | ESOL | cLogP | TPSA |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in bench.iterrows():
        if r["label"] == "soluble_relative":
            meas = "400–1000x (relative)"
        elif r["label"] == "conditional":
            meas = "acetate only" if pd.isna(r["solubility_mM"]) else f"{r['solubility_mM']:g} mM (acetate)"
        elif pd.isna(r["solubility_mM"]):
            meas = "insoluble"
        else:
            meas = f"{r['solubility_mM']:g} mM"
        lines.append(
            f"| {r['name']} | {r['label']} | {meas} | {r['chemprop_logS']:.2f} | "
            f"{r['xgboost_logS']:.2f} | {r['esol_logS']:.2f} | {r['clogp']:.2f} | {r['tpsa']:.0f} |"
        )
    lines += [
        "",
        "## Interpretation",
        "",
        "- AUC 1.0 = perfect ranking; 0.5 = random.",
        "- If Chemprop/XGBoost are near 0.5, the small-molecule model has not learned the linker hydrophilicity prior.",
        "- If cLogP is near 0.5, it confirms the literature observation that ALogP alone is insufficient.",
        "- The benchmark is small (n≈9); treat it as a directional test, not a precise estimate.",
        "",
        "## Files",
        "",
        "- `results/metrics/linker_payload_benchmark_metrics.csv`",
        "- `results/predictions/linker_payload_benchmark_predictions.csv`",
    ]
    (ROOT / "reports/linker_payload_benchmark_eval.md").write_text("\n".join(lines), encoding="utf-8")
    print(metrics.to_string(index=False))
    print("Numeric Spearman (soluble subset):", num_rho)
    print("Wrote reports/linker_payload_benchmark_eval.md")


if __name__ == "__main__":
    main()
