#!/usr/bin/env python3
"""Evaluate the Chemprop solubility model and compare it with descriptor baselines.

Inputs:
    data/processed/{train,valid,test}.csv
    results/predictions/chemprop_{train,valid,test}.csv
    results/predictions/descriptor_models_predictions.csv

Outputs:
    results/predictions/chemprop_combined_predictions.csv
    results/metrics/chemprop_metrics.csv
    results/metrics/solubility_model_comparison.csv
    results/figures/chemprop_parity.png
    results/figures/model_comparison.png
    reports/solubility_model_report.md

Run:
    python scripts/03_evaluate_models.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score


def metrics(y_true, y_pred) -> dict:
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    if np.std(y_true) == 0 or np.std(y_pred) == 0:
        rho = np.nan
    else:
        rho = spearmanr(y_true, y_pred).correlation
    return {
        "n": int(len(y_true)),
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "r2": float(r2_score(y_true, y_pred)),
        "spearman": float(rho) if rho == rho else np.nan,
    }


def main() -> None:
    root = Path(".")
    rows = []
    preds = []

    for split in ["train", "valid", "test"]:
        inp = pd.read_csv(root / f"data/processed/{split}.csv")
        out = pd.read_csv(root / f"results/predictions/chemprop_{split}.csv")
        if len(inp) != len(out):
            raise ValueError(f"{split}: input rows {len(inp)} != prediction rows {len(out)}")

        out = out.rename(columns={"logS": "pred"})
        merged = inp[["ID", "SMILES", "logS"]].merge(
            out[["ID", "pred"]], on="ID", how="left", validate="one_to_one"
        )
        if merged["pred"].isna().any():
            raise ValueError(f"{split}: missing predictions after merge")

        m = metrics(merged["logS"], merged["pred"])
        rows.append({"model": "chemprop", "split": split, **m})
        preds.append(
            pd.DataFrame(
                {
                    "model": "chemprop",
                    "split": split,
                    "ID": merged["ID"],
                    "SMILES": merged["SMILES"],
                    "logS": merged["logS"],
                    "pred": merged["pred"],
                }
            )
        )

    chem_metrics = pd.DataFrame(rows)
    chem_preds = pd.concat(preds, ignore_index=True)
    chem_metrics.to_csv(root / "results/metrics/chemprop_metrics.csv", index=False)
    chem_preds.to_csv(
        root / "results/predictions/chemprop_combined_predictions.csv", index=False
    )

    desc_metrics = pd.read_csv(root / "results/metrics/descriptor_models_metrics.csv")
    comparison = pd.concat([desc_metrics, chem_metrics], ignore_index=True)
    comparison.to_csv(
        root / "results/metrics/solubility_model_comparison.csv", index=False
    )

    # Chemprop parity plots
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax, split in zip(axes, ["valid", "test"]):
        sub = chem_preds[chem_preds.split == split]
        ax.scatter(sub["logS"], sub["pred"], s=12, alpha=0.5, edgecolors="none")
        lo = min(sub["logS"].min(), sub["pred"].min()) - 0.5
        hi = max(sub["logS"].max(), sub["pred"].max()) + 0.5
        ax.plot([lo, hi], [lo, hi], "k--", lw=1)
        m = chem_metrics[chem_metrics.split == split].iloc[0]
        ax.set_title(f"Chemprop / {split}\nRMSE={m.rmse:.2f}, R²={m.r2:.2f}")
        ax.set_xlabel("Measured logS")
        ax.set_ylabel("Predicted logS")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    fig.tight_layout()
    fig.savefig(root / "results/figures/chemprop_parity.png", dpi=180)
    plt.close(fig)

    # Model comparison on test
    test = comparison[comparison.split == "test"].set_index("model")
    order = ["mean_baseline", "random_forest", "xgboost", "chemprop"]
    test = test.loc[[m for m in order if m in test.index]]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].bar(test.index, test["rmse"], color=["#B0B0B0", "#F58518", "#54A24B", "#4C78A8"])
    axes[0].set_ylabel("Test RMSE (log units)")
    axes[0].set_title("Test RMSE")
    axes[0].tick_params(axis="x", rotation=20)
    axes[1].bar(test.index, test["spearman"], color=["#B0B0B0", "#F58518", "#54A24B", "#4C78A8"])
    axes[1].set_ylabel("Test Spearman ρ")
    axes[1].set_title("Test rank correlation")
    axes[1].set_ylim(0, 1)
    axes[1].tick_params(axis="x", rotation=20)
    fig.tight_layout()
    fig.savefig(root / "results/figures/model_comparison.png", dpi=180)
    plt.close(fig)

    # Report
    table = comparison.copy()
    for col in ["rmse", "mae", "r2", "spearman"]:
        table[col] = table[col].map(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")
    lines = [
        "# Solubility model report",
        "",
        "Target: AqSolDB `logS` (mol/L). Split: scaffold split from `01_curate_aqsoldb.py` (seed 735).",
        "",
        "## Metrics",
        "",
        "| model | split | n | RMSE | MAE | R² | Spearman |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in table.iterrows():
        lines.append(
            f"| {r['model']} | {r['split']} | {r['n']} | {r['rmse']} | {r['mae']} | {r['r2']} | {r['spearman']} |"
        )

    test_best = comparison[comparison.split == "test"].sort_values("rmse").iloc[0]
    lines += [
        "",
        "## Main result",
        "",
        f"On the scaffold-disjoint test set, **{test_best['model']}** is best: "
        f"RMSE {test_best['rmse']:.3f}, MAE {test_best['mae']:.3f}, "
        f"R² {test_best['r2']:.3f}, Spearman {test_best['spearman']:.3f}.",
        "",
        "## Notes",
        "",
        "- Models are trained on the full curated SMILES (including salts/mixtures).",
        "- Test scaffolds are disjoint from train scaffolds; this is a realistic estimate for new chemotypes.",
        "- Chemprop: 318 K parameters, hidden dim 300, depth 3, dropout 0.1, batch 64, early stopping (best epoch 22).",
        "- Descriptor models: RDKit 2D descriptors + RandomForest / XGBoost.",
        "- The MSA-2–SN38 conjugates are outside the AqSolDB applicability domain. Use these models for **ranking**, not absolute solubility claims; calibrate experimentally.",
        "- A Chemprop ensemble and conformal/ensemble uncertainty are the next step for screening.",
        "",
        "## Files",
        "",
        "- `models/chemprop_solubility/model_0/best.pt`",
        "- `models/descriptor_rf.joblib`, `models/descriptor_xgb.joblib`",
        "- `results/metrics/chemprop_metrics.csv`",
        "- `results/metrics/solubility_model_comparison.csv`",
        "- `results/predictions/chemprop_combined_predictions.csv`",
        "- `results/figures/chemprop_parity.png`",
        "- `results/figures/model_comparison.png`",
    ]
    (root / "reports/solubility_model_report.md").write_text("\n".join(lines), encoding="utf-8")

    print("Chemprop metrics:")
    print(chem_metrics.to_string(index=False))
    print("\nComparison (valid/test):")
    print(
        comparison[comparison.split.isin(["valid", "test"])]
        .sort_values(["split", "rmse"])
        .to_string(index=False)
    )
    print("\nWrote reports/solubility_model_report.md")


if __name__ == "__main__":
    main()
