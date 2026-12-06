#!/usr/bin/env python3
"""Rank the pilot MSA-2–linker–SN38 library.

Inputs:
    data/processed/pilot_conjugates.csv
    results/predictions/pilot_conjugates_ensemble.csv

Outputs:
    results/metrics/pilot_ranking.csv
    results/metrics/pilot_top20_composite.csv
    results/metrics/pilot_top12_diverse.csv
    results/figures/pilot_predicted_solubility.png
    results/figures/pilot_property_space.png
    results/figures/pilot_pareto.png
    results/figures/pilot_uncertainty.png
    results/figures/pilot_architecture_counts.png
    reports/pilot_library_report.md

Run:
    python scripts/06_rank_pilot_library.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem

# Heuristic release scores (0-1). Higher = more likely to release parent drug.
MSA2_RELEASE = {"amide": 0.3, "ester": 0.7}
SN38_RELEASE = {"carbonate": 0.9, "ester": 0.6, "carbamate": 0.4}

ARCH_ORDER = [
    "A_amide_carbonate",
    "B_ester_carbonate",
    "C_amide_ester",
    "D_ester_ester",
    "E_amide_carbamate",
    "F_ester_carbamate",
]
ARCH_COLORS = {
    "A_amide_carbonate": "#4C78A8",
    "B_ester_carbonate": "#F58518",
    "C_amide_ester": "#54A24B",
    "D_ester_ester": "#E45756",
    "E_amide_carbamate": "#72B7B2",
    "F_ester_carbamate": "#B279A2",
}


def zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if std == 0 or not np.isfinite(std):
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - series.mean()) / std


def pareto_rank(F: np.ndarray) -> np.ndarray:
    """Minimization Pareto rank: 1 = non-dominated."""
    n = len(F)
    rank = np.zeros(n, dtype=int)
    for i in range(n):
        dominated = 0
        for j in range(n):
            if i == j:
                continue
            if np.all(F[j] <= F[i]) and np.any(F[j] < F[i]):
                dominated += 1
                break
        rank[i] = dominated + 1
    return rank


def main() -> None:
    root = Path(".")
    lib = pd.read_csv(root / "data/processed/pilot_conjugates.csv")
    pred = pd.read_csv(root / "results/predictions/pilot_conjugates_ensemble.csv")

    pred = pred.rename(columns={"logS": "pred_logS", "logS_unc": "pred_var"})
    df = lib.merge(pred[["ID", "pred_logS", "pred_var"]], on="ID", how="left", validate="one_to_one")
    if df[["pred_logS", "pred_var"]].isna().any().any():
        raise ValueError("Missing predictions for some pilot conjugates")

    df["pred_var"] = df["pred_var"].clip(lower=0)
    df["pred_std"] = np.sqrt(df["pred_var"])

    df["release_score"] = (
        df["msa2_linkage"].map(MSA2_RELEASE) * 0.5
        + df["sn38_linkage"].map(SN38_RELEASE) * 0.5
    )

    df["sol_z"] = zscore(df["pred_logS"])
    df["release_z"] = zscore(df["release_score"])
    df["polarity_z"] = zscore(df["TPSA"])
    df["lipo_z"] = zscore(-df["cLogP"])
    df["synth_z"] = zscore(df["synth_score"])
    df["unc_z"] = zscore(-df["pred_std"])

    # Composite: solubility 30%, release 25%, polarity 15%, lipophilicity 10%,
    # synthesizability 10%, uncertainty 10%.
    df["composite_score"] = (
        0.30 * df["sol_z"]
        + 0.25 * df["release_z"]
        + 0.15 * df["polarity_z"]
        + 0.10 * df["lipo_z"]
        + 0.10 * df["synth_z"]
        + 0.10 * df["unc_z"]
    )
    df["rank_composite"] = df["composite_score"].rank(ascending=False, method="min").astype(int)

    # Pareto objectives (minimize): -solubility, cLogP, -TPSA, -release, std, -synth
    F = np.column_stack(
        [
            -df["pred_logS"].values,
            df["cLogP"].values,
            -df["TPSA"].values,
            -df["release_score"].values,
            df["pred_std"].values,
            -df["synth_score"].values,
        ]
    )
    df["pareto_rank"] = pareto_rank(F)
    df["is_pareto"] = df["pareto_rank"] == 1

    # Flags
    df["high_lipophilicity"] = df["cLogP"] > 7.0
    df["high_uncertainty"] = df["pred_std"] > df["pred_std"].quantile(0.75)
    df["lactonization_risk"] = df["lactonization_risk"].astype(bool)
    df["long_peg"] = df["linker"].str.count("OCCO") >= 3

    df = df.sort_values("composite_score", ascending=False).reset_index(drop=True)
    df.to_csv(root / "results/metrics/pilot_ranking.csv", index=False)

    top20 = df.head(20).copy()
    top20.to_csv(root / "results/metrics/pilot_top20_composite.csv", index=False)

    # Diverse top 12: top 2 per architecture by composite score.
    selected = []
    for arch in ARCH_ORDER:
        sub = df[df.architecture == arch].sort_values("composite_score", ascending=False)
        selected.extend(sub.head(2).index.tolist())
    if len(selected) < 12:
        for idx in df.index:
            if idx not in selected:
                selected.append(idx)
            if len(selected) >= 12:
                break
    selected = sorted(
        selected, key=lambda i: df.loc[i, "composite_score"], reverse=True
    )[:12]

    df["top12_diverse"] = False
    df.loc[selected, "top12_diverse"] = True
    df.to_csv(root / "results/metrics/pilot_ranking.csv", index=False)
    top12 = df.loc[selected].copy()
    top12.to_csv(root / "results/metrics/pilot_top12_diverse.csv", index=False)

    # Plots
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.hist(df["pred_logS"], bins=30, color="#4C78A8", alpha=0.85)
    ax.axvline(df["pred_logS"].median(), color="black", ls="--", lw=1, label=f"median {df['pred_logS'].median():.2f}")
    ax.axvline(-4.0, color="#E45756", ls=":", lw=1, label="logS = -4")
    ax.set_xlabel("Predicted logS (mol/L)")
    ax.set_ylabel("Count")
    ax.set_title("Pilot library: predicted solubility (5-model Chemprop ensemble)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(root / "results/figures/pilot_predicted_solubility.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    for arch in ARCH_ORDER:
        sub = df[df.architecture == arch]
        ax.scatter(sub["cLogP"], sub["pred_logS"], s=22, alpha=0.6, label=arch, color=ARCH_COLORS[arch])
    ax.scatter(
        top12["cLogP"],
        top12["pred_logS"],
        s=110,
        facecolors="none",
        edgecolors="black",
        linewidths=1.2,
        label="top 12 diverse",
    )
    ax.set_xlabel("cLogP")
    ax.set_ylabel("Predicted logS")
    ax.set_title("Pilot library property space")
    ax.legend(frameon=False, fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(root / "results/figures/pilot_property_space.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    for arch in ARCH_ORDER:
        sub = df[df.architecture == arch]
        ax.scatter(sub["release_score"], sub["pred_logS"], s=22, alpha=0.6, label=arch, color=ARCH_COLORS[arch])
    pareto = df[df.is_pareto]
    ax.scatter(
        pareto["release_score"],
        pareto["pred_logS"],
        s=90,
        facecolors="none",
        edgecolors="black",
        linewidths=1.0,
        label="Pareto front",
    )
    ax.set_xlabel("Heuristic release score (0-1)")
    ax.set_ylabel("Predicted logS")
    ax.set_title("Solubility vs release trade-off")
    ax.legend(frameon=False, fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(root / "results/figures/pilot_pareto.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    for arch in ARCH_ORDER:
        sub = df[df.architecture == arch]
        ax.scatter(sub["pred_std"], sub["pred_logS"], s=22, alpha=0.6, label=arch, color=ARCH_COLORS[arch])
    ax.set_xlabel("Ensemble std (log units)")
    ax.set_ylabel("Predicted logS")
    ax.set_title("Prediction vs ensemble disagreement")
    ax.legend(frameon=False, fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(root / "results/figures/pilot_uncertainty.png", dpi=180)
    plt.close(fig)

    counts = df["architecture"].value_counts().reindex(ARCH_ORDER)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar(range(len(counts)), counts.values, color=[ARCH_COLORS[a] for a in counts.index])
    ax.set_xticks(range(len(counts)))
    ax.set_xticklabels(counts.index, rotation=25, ha="right", fontsize=8)
    ax.set_ylabel("Count")
    ax.set_title("Pilot library architecture composition")
    fig.tight_layout()
    fig.savefig(root / "results/figures/pilot_architecture_counts.png", dpi=180)
    plt.close(fig)

    # Markdown helper
    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = []
        for _, r in frame.iterrows():
            rows.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
        return "\n".join([header, sep] + rows)

    show_cols = [
        "ID",
        "architecture",
        "linker",
        "pred_logS",
        "pred_std",
        "cLogP",
        "TPSA",
        "release_score",
        "synth_score",
        "composite_score",
        "lactonization_risk",
        "high_lipophilicity",
    ]
    top20_show = top20[show_cols].copy()
    top12_show = top12[show_cols].copy()
    for frame in [top20_show, top12_show]:
        for col in ["pred_logS", "pred_std", "cLogP", "TPSA", "composite_score"]:
            frame[col] = frame[col].map(lambda x: f"{x:.2f}")
        frame["release_score"] = frame["release_score"].map(lambda x: f"{x:.2f}")
        frame["synth_score"] = frame["synth_score"].map(lambda x: f"{x:.2f}")

    lines = [
        "# Pilot MSA-2–linker–SN38 library report",
        "",
        "## Library",
        "",
        f"- **{len(df)} unique conjugates** assembled from 116 unique linker building blocks.",
        f"- MW range: {df['MW'].min():.1f}–{df['MW'].max():.1f}",
        f"- cLogP range: {df['cLogP'].min():.2f}–{df['cLogP'].max():.2f}",
        f"- TPSA range: {df['TPSA'].min():.1f}–{df['TPSA'].max():.1f}",
        "",
        "Architecture counts:",
        "",
        "| Architecture | n |",
        "|---|---:|",
    ]
    for arch in ARCH_ORDER:
        lines.append(f"| {arch} | {int((df['architecture'] == arch).sum())} |")
    lines += [
        "",
        "## Predicted solubility (5-model Chemprop ensemble)",
        "",
        "> The model is trained on AqSolDB small molecules. These conjugates are far outside the applicability domain. Use **relative ranking only**; absolute values are not reliable.",
        "",
        f"- Mean predicted logS: {df['pred_logS'].mean():.2f}",
        f"- Median predicted logS: {df['pred_logS'].median():.2f}",
        f"- Range: {df['pred_logS'].min():.2f} to {df['pred_logS'].max():.2f}",
        f"- Predicted logS ≥ -3: {(df['pred_logS'] >= -3).sum()} / {len(df)}",
        f"- Predicted logS ≥ -4: {(df['pred_logS'] >= -4).sum()} / {len(df)}",
        f"- Predicted logS ≥ -5: {(df['pred_logS'] >= -5).sum()} / {len(df)}",
        f"- Ensemble std: mean {df['pred_std'].mean():.2f}, range {df['pred_std'].min():.2f}–{df['pred_std'].max():.2f}",
        "",
        "No candidate is predicted at 1 mg/mL (≈ logS -3 for MW ~800). This is expected for large, lipophilic conjugates and reflects the model's limitations; it does not mean the library is unusable. The ranking is for prioritization, not a solubility verdict.",
        "",
        "## Top 20 by composite score",
        "",
        "Composite = 0.30 solubility + 0.25 release + 0.15 TPSA + 0.10 low cLogP + 0.10 synthesizability + 0.10 low uncertainty (z-scored).",
        "",
        table_md(top20_show, show_cols),
        "",
        "## Top 12 diverse selection",
        "",
        "Selection: top 2 per architecture by composite score (12 total), sorted by composite.",
        "",
        table_md(top12_show, show_cols),
        "",
        "## Release-score heuristic",
        "",
        "| Linkage | Score |",
        "|---|---:|",
        "| MSA-2 amide | 0.3 |",
        "| MSA-2 ester | 0.7 |",
        "| SN38 carbonate | 0.9 |",
        "| SN38 ester | 0.6 |",
        "| SN38 carbamate | 0.4 |",
        "",
        "These are heuristics, not measured release rates. MSA-2 esters carry a lactonization risk; SN38 carbamates may be too stable.",
        "",
        "## Observations",
        "",
        "- Highest predicted solubility is concentrated in architecture E (amide + carbamate), but carbamate release is likely slow.",
        "- Architecture B (ester + carbonate) has the best release score; its composite rank depends on the solubility penalty.",
        "- MSA-2 ester architectures (B/D/F) carry lactonization risk; check chemically before synthesis.",
        "- Several candidates have cLogP > 7; they are flagged and should be treated cautiously.",
        "- Top composite candidates use long PEG spacers (4–6 EG units). This improves predicted solubility but raises MW and may reduce permeability; test a PEG-length series rather than a single long PEG.",
        "",
        "## Recommended starting set (for chemistry review)",
        "",
        "These are suggestions, not experimentally validated choices. Include a positive control and a PEG-length series.",
        "",
        "- **Primary (no lactonization, carbonate release):** `PILOT-0026` — A, PEG6, pred logS -3.24, release 0.60.",
        "- **Alternative (best release; lactonization risk):** `PILOT-0061` — B, PEG6, pred logS -3.71, release 0.80.",
        "- **Alternative (highest predicted solubility; slow carbamate):** `PILOT-0172` — E, PEG6, pred logS -3.17, release 0.35.",
        "- **PEG-length series:** A: `PILOT-0026` (PEG6), `PILOT-0025` (PEG5), `PILOT-0024` (PEG4); B: `PILOT-0061` (PEG6), `PILOT-0060` (PEG5), `PILOT-0059` (PEG4).",
        "- **Short-linker positive controls:** `PILOT-0021` (A, ethanolamine; pred -5.55) or `PILOT-0018` (A, 3-aminopropanol); `PILOT-0056` (B, ethylene glycol; pred -5.95; lactonization risk) or `PILOT-0052` (B, 1,3-propanediol).",
        "- **Different release chemistry:** `PILOT-0070` (C, amide+ester; pred -5.17, release 0.45) or `PILOT-0104` (D, ester+ester; pred -5.52, release 0.65).",
        "",
        "## Caveats",
        "",
        "- **Out-of-domain predictions:** no experimental solubility for conjugates yet.",
        "- **Release scores are heuristic:** no measured hydrolysis/plasma stability.",
        "- **Uncertainty is not calibrated:** ensemble std is a disagreement signal, not a confidence interval.",
        "- **Synthesizability:** SAscore is a rough estimate; carbonate/carbamate steps need p-nitrophenyl carbonate/CDI chemistry, not phosgene.",
        "- **No activity data:** assumes both parent drugs are released and retain activity.",
        "- **Regioisomers:** linkers with multiple OH/NH sites can produce multiple distinct conjugates; they are retained as separate molecules and may share the same linker SMILES.",
        "",
        "## Files",
        "",
        "- `data/processed/pilot_conjugates.csv`",
        "- `data/processed/pilot_conjugates.sdf`",
        "- `results/predictions/pilot_conjugates_ensemble.csv`",
        "- `results/metrics/pilot_ranking.csv`",
        "- `results/metrics/pilot_top20_composite.csv`",
        "- `results/metrics/pilot_top12_diverse.csv`",
        "- `results/figures/pilot_predicted_solubility.png`",
        "- `results/figures/pilot_property_space.png`",
        "- `results/figures/pilot_pareto.png`",
        "- `results/figures/pilot_uncertainty.png`",
        "- `results/figures/pilot_architecture_counts.png`",
    ]
    (root / "reports/pilot_library_report.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"Ranked {len(df)} conjugates.")
    print("Top 12 diverse:")
    print(top12[["ID", "architecture", "pred_logS", "pred_std", "cLogP", "TPSA", "release_score", "composite_score"]].to_string(index=False))
    print("\nWrote reports/pilot_library_report.md")


if __name__ == "__main__":
    main()
