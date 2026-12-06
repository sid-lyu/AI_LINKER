#!/usr/bin/env python3
"""Evaluate the 5-model Chemprop ensemble and its uncertainty.

Inputs:
    data/processed/{train,valid,test}.csv
    results/predictions/chemprop_ensemble_{train,valid,test}.csv
    results/predictions/chemprop_ensemble_test_individual.csv
    results/metrics/chemprop_metrics.csv

Outputs:
    results/predictions/chemprop_ensemble_combined_predictions.csv
    results/metrics/chemprop_ensemble_metrics.csv
    results/metrics/chemprop_ensemble_member_metrics.csv
    results/metrics/chemprop_ensemble_comparison.csv
    results/metrics/ensemble_uncertainty_diagnostics.csv
    results/metrics/ensemble_uncertainty_bins.csv
    results/figures/chemprop_ensemble_parity.png
    results/figures/chemprop_ensemble_uncertainty.png
    results/figures/ensemble_vs_single.png
    reports/chemprop_ensemble_report.md

Run:
    python scripts/04_evaluate_ensemble.py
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
    frames = []
    rows = []

    for split in ["train", "valid", "test"]:
        inp = pd.read_csv(root / f"data/processed/{split}.csv")
        out = pd.read_csv(root / f"results/predictions/chemprop_ensemble_{split}.csv")
        out = out.rename(columns={"logS": "pred", "logS_unc": "pred_var"})
        merged = inp[["ID", "SMILES", "logS"]].merge(
            out[["ID", "pred", "pred_var"]], on="ID", how="left", validate="one_to_one"
        )
        if merged[["pred", "pred_var"]].isna().any().any():
            raise ValueError(f"{split}: missing ensemble predictions")
        merged["pred_var"] = merged["pred_var"].clip(lower=0)
        merged["pred_std"] = np.sqrt(merged["pred_var"])
        merged["split"] = split
        frames.append(merged)
        rows.append({"model": "chemprop_ensemble", "split": split, **metrics(merged["logS"], merged["pred"])})

    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(
        root / "results/predictions/chemprop_ensemble_combined_predictions.csv", index=False
    )
    ensemble_metrics = pd.DataFrame(rows)
    ensemble_metrics.to_csv(root / "results/metrics/chemprop_ensemble_metrics.csv", index=False)

    # Per-member metrics on test
    member = pd.read_csv(
        root / "results/predictions/chemprop_ensemble_test_individual.csv"
    )
    inp_test = pd.read_csv(root / "data/processed/test.csv")
    model_cols = [c for c in member.columns if c.startswith("logS_model_")]
    member = inp_test[["ID", "logS"]].merge(
        member[["ID"] + model_cols], on="ID", how="left", validate="one_to_one"
    )
    member_rows = []
    for col in model_cols:
        member_rows.append({"model": col.replace("logS_", ""), **metrics(member["logS"], member[col])})
    member_metrics = pd.DataFrame(member_rows)
    member_metrics.to_csv(
        root / "results/metrics/chemprop_ensemble_member_metrics.csv", index=False
    )

    # Single-model vs ensemble comparison on test
    single = pd.read_csv(root / "results/metrics/chemprop_metrics.csv")
    single = single[single.split == "test"].copy()
    single["model"] = "chemprop_single"
    ens_test = ensemble_metrics[ensemble_metrics.split == "test"].copy()
    comparison = pd.concat([single, ens_test], ignore_index=True)
    comparison.to_csv(
        root / "results/metrics/chemprop_ensemble_comparison.csv", index=False
    )

    # Uncertainty diagnostics (test)
    test = combined[combined.split == "test"].copy()
    test["abs_error"] = (test["logS"] - test["pred"]).abs()
    if test["pred_std"].std() > 0:
        rho_unc = spearmanr(test["pred_std"], test["abs_error"]).correlation
    else:
        rho_unc = np.nan
    diagnostics = {
        "n_test": int(len(test)),
        "mean_pred_std": float(test["pred_std"].mean()),
        "median_pred_std": float(test["pred_std"].median()),
        "mean_abs_error": float(test["abs_error"].mean()),
        "rmse": float(np.sqrt(np.mean((test["logS"] - test["pred"]) ** 2))),
        "spearman_unc_vs_abs_error": float(rho_unc) if rho_unc == rho_unc else np.nan,
        "coverage_1sigma": float((test["abs_error"] <= test["pred_std"]).mean()),
        "coverage_2sigma": float((test["abs_error"] <= 2 * test["pred_std"]).mean()),
        "coverage_1_96sigma": float((test["abs_error"] <= 1.96 * test["pred_std"]).mean()),
    }
    pd.DataFrame([diagnostics]).to_csv(
        root / "results/metrics/ensemble_uncertainty_diagnostics.csv", index=False
    )

    # Uncertainty bins
    test["unc_bin"] = pd.qcut(test["pred_std"], q=4, labels=False, duplicates="drop")
    bins = (
        test.groupby("unc_bin")
        .agg(
            n=("abs_error", "size"),
            pred_std_mean=("pred_std", "mean"),
            rmse=("abs_error", lambda x: float(np.sqrt(np.mean(np.square(x))))),
            mae=("abs_error", "mean"),
        )
        .reset_index()
    )
    bins.to_csv(root / "results/metrics/ensemble_uncertainty_bins.csv", index=False)

    # Parity plot with error bars
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax, split in zip(axes, ["valid", "test"]):
        sub = combined[combined.split == split]
        ax.errorbar(
            sub["logS"],
            sub["pred"],
            yerr=1.96 * sub["pred_std"],
            fmt="o",
            ms=3,
            alpha=0.35,
            ecolor="#9ECAE1",
            elinewidth=0.6,
            capsize=0,
            markeredgewidth=0,
            color="#4C78A8",
        )
        lo = min(sub["logS"].min(), sub["pred"].min()) - 0.5
        hi = max(sub["logS"].max(), sub["pred"].max()) + 0.5
        ax.plot([lo, hi], [lo, hi], "k--", lw=1)
        m = ensemble_metrics[ensemble_metrics.split == split].iloc[0]
        ax.set_title(f"5-model ensemble / {split}\nRMSE={m.rmse:.2f}, R²={m.r2:.2f}")
        ax.set_xlabel("Measured logS")
        ax.set_ylabel("Predicted logS")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    fig.tight_layout()
    fig.savefig(root / "results/figures/chemprop_ensemble_parity.png", dpi=180)
    plt.close(fig)

    # Uncertainty diagnostics plot
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    axes[0].scatter(test["pred_std"], test["abs_error"], s=10, alpha=0.45, edgecolors="none", color="#4C78A8")
    axes[0].set_xlabel("Ensemble std (log units)")
    axes[0].set_ylabel("Absolute error (log units)")
    axes[0].set_title(
        f"Uncertainty vs error (test)\nSpearman={diagnostics['spearman_unc_vs_abs_error']:.2f}"
    )
    axes[1].hist(test["pred_std"], bins=40, color="#4C78A8", alpha=0.8)
    axes[1].set_xlabel("Ensemble std (log units)")
    axes[1].set_ylabel("Count")
    axes[1].set_title("Uncertainty distribution (test)")
    fig.tight_layout()
    fig.savefig(root / "results/figures/chemprop_ensemble_uncertainty.png", dpi=180)
    plt.close(fig)

    # Single vs ensemble comparison
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    labels = ["single", "ensemble"]
    rmse_vals = [
        float(single["rmse"].iloc[0]),
        float(ens_test["rmse"].iloc[0]),
    ]
    r2_vals = [
        float(single["r2"].iloc[0]),
        float(ens_test["r2"].iloc[0]),
    ]
    axes[0].bar(labels, rmse_vals, color=["#F58518", "#4C78A8"])
    axes[0].set_ylabel("Test RMSE (log units)")
    axes[0].set_title("Single model vs 5-model ensemble")
    for i, v in enumerate(rmse_vals):
        axes[0].text(i, v, f"{v:.3f}", ha="center", va="bottom")
    axes[1].bar(labels, r2_vals, color=["#F58518", "#4C78A8"])
    axes[1].set_ylabel("Test R²")
    axes[1].set_ylim(0, 1)
    axes[1].set_title("Test R²")
    for i, v in enumerate(r2_vals):
        axes[1].text(i, v, f"{v:.3f}", ha="center", va="bottom")
    fig.tight_layout()
    fig.savefig(root / "results/figures/ensemble_vs_single.png", dpi=180)
    plt.close(fig)

    # Report
    lines = [
        "# Chemprop 5-model ensemble report",
        "",
        "Target: AqSolDB `logS` (mol/L). Scaffold split seed 735.",
        "",
        "## Ensemble vs single model (test)",
        "",
        "| Model | n | RMSE | MAE | R² | Spearman |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in comparison.iterrows():
        lines.append(
            f"| {r['model']} | {r['n']} | {r['rmse']:.3f} | {r['mae']:.3f} | {r['r2']:.3f} | {r['spearman']:.3f} |"
        )
    lines += [
        "",
        "## Ensemble metrics (all splits)",
        "",
        "| Split | n | RMSE | MAE | R² | Spearman |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in ensemble_metrics.iterrows():
        lines.append(
            f"| {r['split']} | {r['n']} | {r['rmse']:.3f} | {r['mae']:.3f} | {r['r2']:.3f} | {r['spearman']:.3f} |"
        )
    lines += [
        "",
        "## Individual ensemble members (test)",
        "",
        "| Model | RMSE | MAE | R² | Spearman |",
        "|---|---:|---:|---:|---:|",
    ]
    for _, r in member_metrics.iterrows():
        lines.append(
            f"| {r['model']} | {r['rmse']:.3f} | {r['mae']:.3f} | {r['r2']:.3f} | {r['spearman']:.3f} |"
        )
    lines += [
        "",
        "## Uncertainty diagnostics (test)",
        "",
        "| Metric | Value |",
        "|---|---:|",
        f"| Mean ensemble std | {diagnostics['mean_pred_std']:.3f} |",
        f"| Median ensemble std | {diagnostics['median_pred_std']:.3f} |",
        f"| Mean absolute error | {diagnostics['mean_abs_error']:.3f} |",
        f"| Spearman(std, abs error) | {diagnostics['spearman_unc_vs_abs_error']:.3f} |",
        f"| Coverage ±1σ | {diagnostics['coverage_1sigma']:.3f} |",
        f"| Coverage ±2σ | {diagnostics['coverage_2sigma']:.3f} |",
        f"| Coverage ±1.96σ | {diagnostics['coverage_1_96sigma']:.3f} |",
        "",
        "> Chemprop writes the **ensemble variance** in the `logS_unc` column; the report converts it to standard deviation with `sqrt(logS_unc)`.",
        "",
        "## Notes",
        "",
        "- The 5 members use the same scaffold split and training config but different random seeds.",
        "- Ensemble averaging slightly changes the point predictions; the main value is the uncertainty estimate.",
        "- Ensemble disagreement is **not calibrated**. Coverage may be below nominal, especially for low-solubility outliers.",
        "- Next: conformal calibration on a held-out calibration set / experimental conjugates; then use mean + std for multi-objective ranking.",
        "- Conjugates remain out-of-domain; use the ensemble for relative ranking, not absolute claims.",
        "",
        "## Files",
        "",
        "- `models/chemprop_solubility_ensemble/model_0..4/best.pt`",
        "- `results/predictions/chemprop_ensemble_combined_predictions.csv`",
        "- `results/metrics/chemprop_ensemble_metrics.csv`",
        "- `results/metrics/chemprop_ensemble_member_metrics.csv`",
        "- `results/metrics/chemprop_ensemble_comparison.csv`",
        "- `results/metrics/ensemble_uncertainty_diagnostics.csv`",
        "- `results/metrics/ensemble_uncertainty_bins.csv`",
        "- `results/figures/chemprop_ensemble_parity.png`",
        "- `results/figures/chemprop_ensemble_uncertainty.png`",
        "- `results/figures/ensemble_vs_single.png`",
    ]
    (root / "reports/chemprop_ensemble_report.md").write_text("\n".join(lines), encoding="utf-8")

    print("Ensemble metrics:")
    print(ensemble_metrics.to_string(index=False))
    print("\nSingle vs ensemble (test):")
    print(comparison.to_string(index=False))
    print("\nUncertainty diagnostics:")
    for k, v in diagnostics.items():
        print(f"  {k}: {v}")
    print("\nWrote reports/chemprop_ensemble_report.md")


if __name__ == "__main__":
    main()
