#!/usr/bin/env python3
"""Evaluate the CheMeleon fine-tuned model on the AqSolDB test set.

CheMeleon is a Chemprop D-MPNN foundation model:
    - 8.7M message-passing params + 615K FFN = 9.3M total
    - pretrained on ~1M PubChem molecules with Mordred descriptors
    - fine-tuned here on the same AqSolDB train/valid/test split as Chemprop.

Outputs:
    results/metrics/chemeleon_test_metrics.csv
    results/predictions/chemeleon_test_predictions.csv
    reports/chemeleon_retraining.md

Run:
    python scripts/28_evaluate_chemeleon.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

ROOT = Path(__file__).resolve().parents[1]


def metrics(y, p):
    return {
        "n": len(y),
        "rmse": float(np.sqrt(mean_squared_error(y, p))),
        "mae": float(mean_absolute_error(y, p)),
        "r2": float(r2_score(y, p)),
        "spearman": float(spearmanr(y, p).correlation),
    }


def main() -> None:
    test = pd.read_csv(ROOT / "data/processed/test.csv")[["ID", "SMILES", "logS"]]
    pred_path = ROOT / "models/chemprop_chemeleon/model_0/test_predictions.csv"
    if not pred_path.exists():
        raise FileNotFoundError(f"{pred_path} not found; CheMeleon training may still be running")
    pred = pd.read_csv(pred_path)
    print(f"test {len(test)}; pred {len(pred)}; columns {pred.columns.tolist()}")

    if len(pred) != len(test):
        raise ValueError("Prediction length does not match test set")

    # Chemprop preserves input order; verify SMILES, fall back to merge by SMILES.
    if "SMILES" in pred.columns and (pred["SMILES"].values == test["SMILES"].values).all():
        y = test["logS"].values
        p = pred["logS"].values
        out = test.copy()
        out["pred"] = p
    else:
        merged = test.merge(pred[["SMILES", "logS"]], on="SMILES", how="inner", suffixes=("", "_pred"))
        if len(merged) != len(test):
            raise ValueError("Could not align test predictions by SMILES")
        y = merged["logS"].values
        p = merged["logS_pred"].values
        out = merged[["ID", "SMILES", "logS"]].copy()
        out["pred"] = p

    m = metrics(y, p)
    out.to_csv(ROOT / "results/predictions/chemeleon_test_predictions.csv", index=False)
    pd.DataFrame([{"model": "chemeleon_finetuned", **m}]).to_csv(
        ROOT / "results/metrics/chemeleon_test_metrics.csv", index=False
    )

    lines = [
        "# CheMeleon fine-tuning result",
        "",
        "## Model",
        "",
        "- CheMeleon D-MPNN foundation model: **9.3M params** (8.7M message passing + 615K FFN).",
        "- Pretrained on ~1M PubChem molecules with Mordred descriptors; fine-tuned on AqSolDB.",
        "- Same AqSolDB train 8,095 / valid 935 / test 950 as Chemprop.",
        "",
        "## Test metrics",
        "",
        "| model | n | RMSE | MAE | R² | Spearman |",
        "|---|---:|---:|---:|---:|---:|",
        "| Chemprop ensemble (reference) | 950 | 1.006 | 0.698 | 0.811 | 0.903 |",
        "| XGBoost (reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |",
        f"| **CheMeleon fine-tuned** | {m['n']} | **{m['rmse']:.3f}** | **{m['mae']:.3f}** | **{m['r2']:.3f}** | **{m['spearman']:.3f}** |",
        "",
        "## Interpretation",
        "",
        "- If CheMeleon beats Chemprop, the model architecture/pretraining is a useful lever.",
        "- If it does not, the bottleneck is data/domain, not model capacity.",
        "- This is a single seed; an ensemble of 3-5 seeds would be the next step if promising.",
        "",
        "## Files",
        "",
        "- `results/metrics/chemeleon_test_metrics.csv`",
        "- `results/predictions/chemeleon_test_predictions.csv`",
        "- `models/chemprop_chemeleon/model_0/best.pt`",
    ]
    (ROOT / "reports/chemeleon_retraining.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"CheMeleon: RMSE {m['rmse']:.3f}, MAE {m['mae']:.3f}, R2 {m['r2']:.3f}, Spearman {m['spearman']:.3f}")
    print("Wrote reports/chemeleon_retraining.md")


if __name__ == "__main__":
    main()
