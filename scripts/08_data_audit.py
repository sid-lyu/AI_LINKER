#!/usr/bin/env python3
"""Audit the AqSolDB training data and its relevance to the conjugate library.

Outputs:
    results/metrics/data_audit_summary.csv
    results/metrics/data_audit_correlations.csv
    results/metrics/data_audit_model_errors.csv
    results/metrics/data_audit_applicability.csv
    results/metrics/data_audit_split_overlap.csv
    results/figures/data_mw_distribution.png
    results/figures/data_correlation_heatmap.png
    results/figures/data_error_by_mw_group.png
    results/figures/data_applicability_domain.png
    reports/data_audit_report.md

Run:
    python scripts/08_data_audit.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import spearmanr

RDLogger.DisableLog("rdApp.*")


def safe_charge(smiles: str) -> float:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return np.nan
    return float(Chem.GetFormalCharge(mol))


def max_tanimoto_to_train(query_smiles, train_fps):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out = []
    for smi in query_smiles:
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            out.append(np.nan)
            continue
        fp = gen.GetFingerprint(mol)
        sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
        out.append(float(max(sims)) if sims else np.nan)
    return np.array(out)


def main() -> None:
    root = Path(".")
    df = pd.read_csv(root / "data/processed/aqsoldb_clean.csv")
    pilot = pd.read_csv(root / "data/processed/pilot_conjugates.csv")

    df["formal_charge"] = df["SMILES"].map(safe_charge)
    df["charged"] = df["formal_charge"].fillna(0) != 0
    df["abs_logS"] = df["logS"].abs()

    # Summary by split
    summary_rows = []
    for split in ["train", "valid", "test", "all"]:
        sub = df if split == "all" else df[df["split"] == split]
        summary_rows.append(
            {
                "dataset": "AqSolDB",
                "split": split,
                "n": len(sub),
                "mw_median": float(sub["parent_mw"].median()),
                "mw_p95": float(sub["parent_mw"].quantile(0.95)),
                "mw_max": float(sub["parent_mw"].max()),
                "clogp_median": float(sub["parent_logp"].median()),
                "tpsa_median": float(sub["parent_tpsa"].median()),
                "logS_mean": float(sub["logS"].mean()),
                "logS_median": float(sub["logS"].median()),
                "logS_sd": float(sub["logS"].std()),
                "pct_mw_gt_500": float((sub["parent_mw"] > 500).mean() * 100),
                "pct_mw_gt_700": float((sub["parent_mw"] > 700).mean() * 100),
                "pct_multifragment": float((sub["n_fragments"] > 1).mean() * 100),
                "pct_charged": float(sub["charged"].mean() * 100),
                "sd_gt_0_5": float((sub["SD"].fillna(0) > 0.5).mean() * 100),
            }
        )
    summary = pd.DataFrame(summary_rows)
    summary = pd.concat(
        [
            summary,
            pd.DataFrame(
                [
                    {
                        "dataset": "Pilot conjugates",
                        "split": "all",
                        "n": len(pilot),
                        "mw_median": float(pilot["MW"].median()),
                        "mw_p95": float(pilot["MW"].quantile(0.95)),
                        "mw_max": float(pilot["MW"].max()),
                        "clogp_median": float(pilot["cLogP"].median()),
                        "tpsa_median": float(pilot["TPSA"].median()),
                        "logS_mean": np.nan,
                        "logS_median": np.nan,
                        "logS_sd": np.nan,
                        "pct_mw_gt_500": float((pilot["MW"] > 500).mean() * 100),
                        "pct_mw_gt_700": float((pilot["MW"] > 700).mean() * 100),
                        "pct_multifragment": np.nan,
                        "pct_charged": np.nan,
                        "sd_gt_0_5": np.nan,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )
    summary.to_csv(root / "results/metrics/data_audit_summary.csv", index=False)

    # Correlations
    corr_cols = [
        "logS",
        "parent_mw",
        "parent_logp",
        "parent_tpsa",
        "parent_hbd",
        "parent_hba",
        "parent_rotb",
        "parent_heavy_atoms",
        "parent_rings",
        "parent_aromatic_rings",
        "n_fragments",
        "formal_charge",
    ]
    corr_rows = []
    for split in ["train", "test", "all"]:
        sub = df if split == "all" else df[df["split"] == split]
        for col in corr_cols[1:]:
            rho = spearmanr(sub["logS"], sub[col], nan_policy="omit").correlation
            corr_rows.append({"split": split, "feature": col, "spearman_with_logS": rho})
    corr_df = pd.DataFrame(corr_rows)
    corr_df.to_csv(root / "results/metrics/data_audit_correlations.csv", index=False)

    # Model error analysis
    preds = pd.read_csv(root / "results/predictions/chemprop_combined_predictions.csv")
    preds = preds[preds["model"] == "chemprop"].copy()
    merged = preds.merge(
        df[["ID", "parent_mw", "parent_logp", "parent_tpsa", "parent_hbd", "parent_hba",
            "parent_rotb", "parent_heavy_atoms", "parent_rings", "n_fragments",
            "Group", "formal_charge", "charged"]],
        on="ID",
        how="left",
        validate="one_to_one",
    )
    merged["abs_error"] = (merged["logS"] - merged["pred"]).abs()
    merged["mw_bin"] = pd.qcut(merged["parent_mw"], q=4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
    error_rows = []
    for split in ["train", "valid", "test"]:
        sub = merged[merged["split"] == split]
        for bin_name, g in sub.groupby("mw_bin", observed=True):
            error_rows.append(
                {
                    "split": split,
                    "grouping": "MW_quartile",
                    "group": str(bin_name),
                    "n": len(g),
                    "rmse": float(np.sqrt(np.mean((g["logS"] - g["pred"]) ** 2))),
                    "mae": float(g["abs_error"].mean()),
                }
            )
        for group_name, g in sub.groupby("Group", observed=True):
            error_rows.append(
                {
                    "split": split,
                    "grouping": "AqSolDB_Group",
                    "group": str(group_name),
                    "n": len(g),
                    "rmse": float(np.sqrt(np.mean((g["logS"] - g["pred"]) ** 2))),
                    "mae": float(g["abs_error"].mean()),
                }
            )
        for frag_name, g in sub.groupby(sub["n_fragments"] > 1, observed=True):
            error_rows.append(
                {
                    "split": split,
                    "grouping": "multi_fragment",
                    "group": "multi" if frag_name else "single",
                    "n": len(g),
                    "rmse": float(np.sqrt(np.mean((g["logS"] - g["pred"]) ** 2))),
                    "mae": float(g["abs_error"].mean()),
                }
            )
        for charge_name, g in sub.groupby("charged", observed=True):
            error_rows.append(
                {
                    "split": split,
                    "grouping": "charged",
                    "group": "charged" if charge_name else "neutral",
                    "n": len(g),
                    "rmse": float(np.sqrt(np.mean((g["logS"] - g["pred"]) ** 2))),
                    "mae": float(g["abs_error"].mean()),
                }
            )
    error_df = pd.DataFrame(error_rows)
    error_df.to_csv(root / "results/metrics/data_audit_model_errors.csv", index=False)

    # Split overlap
    def overlap(a, b):
        return len(set(a) & set(b))

    train = df[df["split"] == "train"]
    valid = df[df["split"] == "valid"]
    test = df[df["split"] == "test"]
    overlap_rows = [
        {"pair": "train-valid", "inchikey_overlap": overlap(train["InChIKey"], valid["InChIKey"]),
         "parent_inchikey_overlap": overlap(train["parent_inchikey"], valid["parent_inchikey"]),
         "scaffold_overlap": overlap(train["scaffold_group"], valid["scaffold_group"])},
        {"pair": "train-test", "inchikey_overlap": overlap(train["InChIKey"], test["InChIKey"]),
         "parent_inchikey_overlap": overlap(train["parent_inchikey"], test["parent_inchikey"]),
         "scaffold_overlap": overlap(train["scaffold_group"], test["scaffold_group"])},
        {"pair": "valid-test", "inchikey_overlap": overlap(valid["InChIKey"], test["InChIKey"]),
         "parent_inchikey_overlap": overlap(valid["parent_inchikey"], test["parent_inchikey"]),
         "scaffold_overlap": overlap(valid["scaffold_group"], test["scaffold_group"])},
    ]
    overlap_df = pd.DataFrame(overlap_rows)
    overlap_df.to_csv(root / "results/metrics/data_audit_split_overlap.csv", index=False)

    # Applicability domain: nearest-neighbor Tanimoto to AqSolDB train
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    train_fps = []
    for smi in train["SMILES"].astype(str):
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            train_fps.append(gen.GetFingerprint(mol))
    test_sims = max_tanimoto_to_train(test["SMILES"].astype(str).tolist(), train_fps)
    pilot_sims = max_tanimoto_to_train(pilot["SMILES"].astype(str).tolist(), train_fps)
    ad_rows = []
    for name, sims in [("AqSolDB_test_vs_train", test_sims), ("Pilot_conjugates_vs_AqSolDB_train", pilot_sims)]:
        ad_rows.append(
            {
                "comparison": name,
                "n": len(sims),
                "median_max_tanimoto": float(np.nanmedian(sims)),
                "p10": float(np.nanpercentile(sims, 10)),
                "p90": float(np.nanpercentile(sims, 90)),
                "frac_gt_0.2": float(np.nanmean(sims > 0.2)),
                "frac_gt_0.3": float(np.nanmean(sims > 0.3)),
                "frac_gt_0.4": float(np.nanmean(sims > 0.4)),
                "frac_gt_0.5": float(np.nanmean(sims > 0.5)),
            }
        )
    ad_df = pd.DataFrame(ad_rows)
    ad_df.to_csv(root / "results/metrics/data_audit_applicability.csv", index=False)

    # Figures
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.hist(df["parent_mw"], bins=60, alpha=0.6, label="AqSolDB", color="#4C78A8", density=True)
    ax.hist(pilot["MW"], bins=40, alpha=0.6, label="Pilot conjugates", color="#E45756", density=True)
    ax.axvline(500, color="black", ls="--", lw=1, label="MW 500")
    ax.set_xlabel("Molecular weight")
    ax.set_ylabel("Density")
    ax.set_title("Molecular weight: AqSolDB vs conjugates")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(root / "results/figures/data_mw_distribution.png", dpi=180)
    plt.close(fig)

    corr_matrix = df[corr_cols].corr(method="spearman")
    fig, ax = plt.subplots(figsize=(8, 6.5))
    sns.heatmap(corr_matrix, annot=False, cmap="vlag", center=0, ax=ax)
    ax.set_title("Spearman correlation (AqSolDB)")
    fig.tight_layout()
    fig.savefig(root / "results/figures/data_correlation_heatmap.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    test_err = error_df[(error_df.split == "test") & (error_df.grouping == "MW_quartile")]
    axes[0].bar(test_err["group"], test_err["rmse"], color="#4C78A8")
    axes[0].set_ylabel("Test RMSE")
    axes[0].set_title("Error by molecular-weight quartile")
    test_group = error_df[(error_df.split == "test") & (error_df.grouping == "AqSolDB_Group")]
    axes[1].bar(test_group["group"], test_group["rmse"], color="#54A24B")
    axes[1].set_ylabel("Test RMSE")
    axes[1].set_title("Error by AqSolDB reliability group")
    fig.tight_layout()
    fig.savefig(root / "results/figures/data_error_by_mw_group.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.hist(test_sims, bins=40, alpha=0.6, label="AqSolDB test vs train", color="#4C78A8", density=True)
    ax.hist(pilot_sims, bins=40, alpha=0.6, label="Conjugates vs AqSolDB train", color="#E45756", density=True)
    ax.set_xlabel("Max Tanimoto similarity to AqSolDB train")
    ax.set_ylabel("Density")
    ax.set_title("Applicability domain")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(root / "results/figures/data_applicability_domain.png", dpi=180)
    plt.close(fig)

    # Report
    def md_table(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    summary_show = summary.copy()
    for col in ["mw_median", "mw_p95", "mw_max", "clogp_median", "tpsa_median", "logS_mean", "logS_median", "logS_sd"]:
        summary_show[col] = summary_show[col].map(lambda x: f"{x:.2f}" if pd.notna(x) else "NA")
    for col in ["pct_mw_gt_500", "pct_mw_gt_700", "pct_multifragment", "pct_charged", "sd_gt_0_5"]:
        summary_show[col] = summary_show[col].map(lambda x: f"{x:.1f}" if pd.notna(x) else "NA")

    ad_show = ad_df.copy()
    for col in ["median_max_tanimoto", "p10", "p90", "frac_gt_0.2", "frac_gt_0.3", "frac_gt_0.4", "frac_gt_0.5"]:
        ad_show[col] = ad_show[col].map(lambda x: f"{x:.3f}")

    lines = [
        "# Data audit report",
        "",
        "## AqSolDB vs pilot conjugates",
        "",
        md_table(summary_show, list(summary_show.columns)),
        "",
        "## Label quality",
        "",
        f"- AqSolDB `SD` > 0.5 log units: {float((df['SD'].fillna(0) > 0.5).mean()*100):.1f}% of rows.",
        f"- Multi-source / multi-fragment rows: {float((df['n_fragments'] > 1).mean()*100):.1f}%.",
        f"- Charged molecules: {float((df['formal_charge'].fillna(0) != 0).mean()*100):.1f}%.",
        "- AqSolDB aggregates heterogeneous literature assays; pH/temperature are not uniformly recorded.",
        "",
        "## Correlations with logS",
        "",
        md_table(
            corr_df[corr_df.split == "train"].sort_values("spearman_with_logS", key=lambda s: s.abs(), ascending=False),
            ["feature", "spearman_with_logS"],
        ),
        "",
        "## Model error analysis (Chemprop, test)",
        "",
        md_table(
            error_df[(error_df.split == "test")],
            ["grouping", "group", "n", "rmse", "mae"],
        ),
        "",
        "## Split integrity",
        "",
        md_table(overlap_df, list(overlap_df.columns)),
        "",
        "## Applicability domain",
        "",
        md_table(ad_show, list(ad_show.columns)),
        "",
        "## Interpretation",
        "",
        "- AqSolDB is small-molecule data; the pilot conjugates are substantially larger and have different property ranges.",
        "- If conjugate nearest-neighbor Tanimoto is low, the model is extrapolating; predicted solubility must be treated as relative ranking only.",
        "- The label set is heterogeneous and noisy; adding more curated, condition-matched data should help more than adding parameters.",
        "- The biggest data gap is not 'more small molecules' but 'conjugate-like molecules with measured solubility'.",
        "",
        "## Files",
        "",
        "- `results/metrics/data_audit_summary.csv`",
        "- `results/metrics/data_audit_correlations.csv`",
        "- `results/metrics/data_audit_model_errors.csv`",
        "- `results/metrics/data_audit_split_overlap.csv`",
        "- `results/metrics/data_audit_applicability.csv`",
        "- `results/figures/data_mw_distribution.png`",
        "- `results/figures/data_correlation_heatmap.png`",
        "- `results/figures/data_error_by_mw_group.png`",
        "- `results/figures/data_applicability_domain.png`",
    ]
    (root / "reports/data_audit_report.md").write_text("\n".join(lines), encoding="utf-8")

    print("Summary:")
    print(summary.to_string(index=False))
    print("\nApplicability domain:")
    print(ad_df.to_string(index=False))
    print("\nSplit overlap:")
    print(overlap_df.to_string(index=False))
    print("\nWrote reports/data_audit_report.md")


if __name__ == "__main__":
    main()
