#!/usr/bin/env python3
"""Scale-up analysis: how large is the library, and why brute-force scoring
becomes expensive at this scale.

This script does not train a new model.  It:
    1. loads the large conjugate library
    2. applies the precision-first chemistry filter
    3. computes the cheap rules score
    4. reports the funnel (N -> filtered -> top 1% -> top 0.1%)
    5. estimates brute-force Chemprop cost vs recall-stage cost

The Chemprop throughput is estimated from the measured 8,214-conjugate run
(49.7 s for the 5-model ensemble on the RTX 3080 Ti).

Outputs:
    results/metrics/large_library_funnel.csv
    results/figures/large_library_funnel.png
    reports/large_library_scaleup.md

Run:
    python scripts/18_large_library_scaleup.py
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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

# Measured on the RTX 3080 Ti: 8,214 conjugates x 5 Chemprop models in 49.7 s.
CHEMPROP_RATE = 8214 / 49.7  # molecules / second for the ensemble


def zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if std == 0 or not np.isfinite(std):
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - series.mean()) / std


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default="data/processed/large_conjugates.csv")
    parser.add_argument("--funnel", default="results/metrics/large_library_funnel.csv")
    parser.add_argument("--figure", default="results/figures/large_library_funnel.png")
    parser.add_argument("--report", default="reports/large_library_scaleup.md")
    args = parser.parse_args()

    t0 = time.time()
    root = Path(__file__).resolve().parents[1]
    path = root / args.input
    if not path.exists():
        raise FileNotFoundError(f"{path} not found; run 17_build_large_library.py first")

    usecols = [
        "ID", "SMILES", "architecture", "linker", "msa2_linkage", "sn38_linkage",
        "lactonization_risk", "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds",
        "synth_score",
    ]
    df = pd.read_csv(path, usecols=usecols)
    n = len(df)
    print(f"Loaded {n:,} conjugates", flush=True)

    # Release heuristic (same as the precision-first ranking)
    msa2_release = {"amide": 0.3, "ester": 0.7}
    sn38_release = {"carbonate": 0.9, "ester": 0.6, "carbamate": 0.4}
    df["release_score"] = (
        df["msa2_linkage"].map(msa2_release) * 0.5
        + df["sn38_linkage"].map(sn38_release) * 0.5
    )
    df["rules_score"] = (
        0.40 * zscore(df["TPSA"])
        + 0.30 * zscore(df["synth_score"])
        + 0.20 * zscore(df["release_score"])
        + 0.10 * zscore(-df["cLogP"])
    )

    # Broad developability filter: keep all architectures for ML ranking.
    broad_mask = (
        (df["MW"] <= 1100)
        & (df["cLogP"] <= 8.5)
        & (df["TPSA"] >= 170)
        & (df["HBD"] <= 8)
        & (df["HBA"] <= 25)
        & (df["RotBonds"] <= 30)
        & (df["synth_score"] >= 0.40)
    )
    broad = df[broad_mask].sort_values("rules_score", ascending=False)
    n_broad = len(broad)

    # Strict precision-first filter (same as the first synthesis batch).
    strict_mask = (
        broad_mask
        & (df["msa2_linkage"] == "amide")
        & (df["release_score"] >= 0.50)
        & (df["MW"] <= 1050)
        & (df["cLogP"] <= 7.5)
        & (df["HBD"] <= 6)
        & (df["HBA"] <= 22)
    )
    filtered = df[strict_mask].sort_values("rules_score", ascending=False)
    n_filtered = len(filtered)

    # Funnel sizes
    top_1pct_broad = max(1, int(round(n_broad * 0.01)))
    top_01pct_broad = max(1, int(round(n_broad * 0.001)))
    top_100 = min(100, n_filtered)
    funnel = [
        ("All enumerated conjugates", n),
        ("Broad developability filter", n_broad),
        ("Strict precision filter (A only)", n_filtered),
        ("Cheap rules top 1% of broad", min(top_1pct_broad, n_broad)),
        ("Cheap rules top 0.1% of broad", min(top_01pct_broad, n_broad)),
        ("Final synthesis review (top 100)", top_100),
    ]
    funnel_df = pd.DataFrame(funnel, columns=["stage", "n"])
    funnel_df["fraction_of_all"] = funnel_df["n"] / n
    funnel_df.to_csv(root / args.funnel, index=False)

    # Architecture counts
    arch_counts = df["architecture"].value_counts().reindex(ARCH_ORDER).fillna(0).astype(int)
    arch_broad = broad["architecture"].value_counts().reindex(ARCH_ORDER).fillna(0).astype(int)
    arch_filtered = filtered["architecture"].value_counts().reindex(ARCH_ORDER).fillna(0).astype(int)

    # Cost estimates
    brute_force_seconds = n / CHEMPROP_RATE
    recall_top1_seconds = min(top_1pct_broad, n_broad) / CHEMPROP_RATE
    recall_top01_seconds = min(top_01pct_broad, n_broad) / CHEMPROP_RATE

    # Figure: funnel (log scale) + architecture composition
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axes[0]
    ax.barh(range(len(funnel_df)), funnel_df["n"].values, color="#4C78A8")
    ax.set_yticks(range(len(funnel_df)))
    ax.set_yticklabels(funnel_df["stage"], fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("Number of candidates (log scale)")
    ax.set_title("Library funnel")
    for i, v in enumerate(funnel_df["n"].values):
        ax.text(v * 1.1, i, f"{v:,}", va="center", fontsize=8)
    ax.invert_yaxis()

    ax = axes[1]
    x = np.arange(len(ARCH_ORDER))
    ax.bar(x - 0.27, arch_counts.values, width=0.27, color=[ARCH_COLORS[a] for a in ARCH_ORDER], label="all")
    ax.bar(x, arch_broad.values, width=0.27, color=[ARCH_COLORS[a] for a in ARCH_ORDER], alpha=0.65, label="broad filter")
    ax.bar(x + 0.27, arch_filtered.values, width=0.27, color=[ARCH_COLORS[a] for a in ARCH_ORDER], alpha=0.35, label="strict filter")
    ax.set_xticks(x)
    ax.set_xticklabels(ARCH_ORDER, rotation=30, ha="right", fontsize=7)
    ax.set_ylabel("Count")
    ax.set_title("Architecture composition")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(root / args.figure, dpi=180)
    plt.close(fig)

    # Report
    def fmt_int(x):
        return f"{int(x):,}"

    lines = [
        "# Large-library scale-up",
        "",
        "## Library",
        "",
        f"- **{fmt_int(n)} unique MSA-2–linker–SN38 conjugates** (reaction-SMARTS enumeration, 6 architectures).",
        f"- Source: `{args.input}`.",
        "- Generated by `scripts/17_build_large_library.py` (2-fragment run 32 s; 3-fragment run 305 s); this analysis loads and scores the precomputed library.",
        "",
        "Architecture counts:",
        "",
        "| Architecture | All | Pass broad filter | Pass strict filter |",
        "|---|---:|---:|---:|",
    ]
    for arch in ARCH_ORDER:
        lines.append(
            f"| {arch} | {fmt_int(arch_counts[arch])} | {fmt_int(arch_broad[arch])} | {fmt_int(arch_filtered[arch])} |"
        )

    lines += [
        "",
        "## Funnel",
        "",
        "| Stage | n | Fraction of all |",
        "|---|---:|---:|",
    ]
    for _, r in funnel_df.iterrows():
        lines.append(f"| {r['stage']} | {fmt_int(r['n'])} | {r['fraction_of_all']*100:.2f}% |")

    lines += [
        "",
        "## Why brute-force scoring is now expensive",
        "",
        f"- Measured Chemprop ensemble throughput: **{CHEMPROP_RATE:.1f} molecules/s** on an RTX 3080 Ti (8,214 conjugates in 49.7 s).",
        f"- Broad developability filter: **{fmt_int(n_broad)}**; strict precision filter: **{fmt_int(n_filtered)}**.",
        f"- Brute-force Chemprop on all **{fmt_int(n)}**: **{brute_force_seconds/60:.1f} min**.",
        f"- Chemprop on the cheap-rules top 1% of the broad set ({fmt_int(min(top_1pct_broad, n_broad))}): **{recall_top1_seconds:.1f} s**.",
        f"- Chemprop on the cheap-rules top 0.1% of the broad set ({fmt_int(min(top_01pct_broad, n_broad))}): **{recall_top01_seconds:.1f} s**.",
        "",
        f"At {fmt_int(n)} candidates, brute force is still feasible (~1.5 h), but at 10^7–10^8 it is not: the cascade becomes mandatory. The same code path scales: cheap rules/surrogate first, Chemprop only on the shortlist.",
        "",
        "## What this means",
        "",
        "- The previous 8,214 library was small enough that brute-force Chemprop was trivially cheap — the user's critique was correct.",
        "- At the new scale, the broad filter still leaves **tens of thousands** of plausible conjugates; simple database filtering cannot pick the top 100. A **recall stage** (rules/surrogate) followed by **Chemprop rank** is the practical way to keep the expensive model on a small shortlist.",
        "- The strict filter is deliberately narrow (A only) for the first synthesis batch; it is not the only way to use the library.",
        "- The next step is to benchmark the recall stage at this scale: run Chemprop on a random seed + held-out sample, train a distilled surrogate, and measure Recall@K of the Chemprop top-K.",
        "",
        "## Files",
        "",
        f"- `{args.input}`",
        "- `data/processed/merged_large_library_summary.json`",
        f"- `{args.funnel}`",
        f"- `{args.figure}`",
        f"- `{args.report}`",
    ]
    (root / args.report).write_text("\n".join(lines), encoding="utf-8")

    print(funnel_df.to_string(index=False))
    print(f"Architecture counts:\n{arch_counts.to_string()}")
    print(f"Brute-force Chemprop: {brute_force_seconds/60:.1f} min")
    print(f"Top-1% Chemprop: {recall_top1_seconds:.1f} s")
    print(f"Wrote {args.report}")


if __name__ == "__main__":
    main()
