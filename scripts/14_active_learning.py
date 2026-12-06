#!/usr/bin/env python3
"""Active-learning batch selection (expected improvement).

Batch 1 is a calibration batch with controls (see 13_high_precision_ranking.py).
Once batch 1 is measured, batch 2 should be chosen to maximize **information
gain per experiment**, not just predicted performance.  This script implements
a simple expected-improvement (EI) acquisition on the Chemprop ensemble:

    z = (mu - target) / sigma
    EI = sigma * (z * Phi(z) + phi(z))

where mu is predicted logS, sigma is ensemble std, and target is the minimum
useful logS (default -4.0, ~0.08 mg/mL for MW 800).

It compares EI with the conservative LCB ranking and writes a proposed
second-round batch.

Outputs:
    results/metrics/active_learning_candidates.csv
    results/figures/active_learning_ei.png
    reports/active_learning_batch.md

Run:
    python scripts/14_active_learning.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

ARCH_COLORS = {
    "A_amide_carbonate": "#4C78A8",
    "B_ester_carbonate": "#F58518",
    "C_amide_ester": "#54A24B",
    "D_ester_ester": "#E45756",
    "E_amide_carbamate": "#72B7B2",
    "F_ester_carbamate": "#B279A2",
}


def main() -> None:
    root = Path(".")
    df = pd.read_csv(root / "results/metrics/high_precision_all.csv")
    target = -4.0

    sigma = df["pred_std"].clip(lower=0.05, upper=1.0)
    z = (df["pred_logS"] - target) / sigma
    df["expected_improvement"] = sigma * (z * norm.cdf(z) + norm.pdf(z))
    df["target_logS"] = target

    # Same conservative chemistry filter as batch 1.
    mask = df["passes_precision_filter"].astype(bool)
    filtered = df[mask].sort_values("expected_improvement", ascending=False).copy()

    # Diversity: at most 2 per architecture in the proposed batch.
    selected = []
    counts = {}
    for idx, row in filtered.iterrows():
        arch = row["architecture"]
        if counts.get(arch, 0) < 2:
            selected.append(idx)
            counts[arch] = counts.get(arch, 0) + 1
        if len(selected) >= 10:
            break
    if len(selected) < 10:
        for idx in filtered.index:
            if idx not in selected:
                selected.append(idx)
            if len(selected) >= 10:
                break

    batch = df.loc[selected].copy()
    batch["selection"] = "EI"
    batch = batch.sort_values("expected_improvement", ascending=False)

    # Compare with the top LCB candidates (already in high_precision_top20_diverse).
    lcb = pd.read_csv(root / "results/metrics/high_precision_top20_diverse.csv").head(10).copy()
    lcb["selection"] = "LCB"

    combined = pd.concat([batch, lcb], ignore_index=True)
    combined.to_csv(root / "results/metrics/active_learning_candidates.csv", index=False)

    # Figure: predicted logS vs uncertainty, EI top 10 highlighted.
    fig, ax = plt.subplots(figsize=(7, 4.8))
    for arch, color in ARCH_COLORS.items():
        sub = df[df.architecture == arch]
        ax.scatter(sub["pred_logS"], sub["pred_std"], s=8, alpha=0.3, color=color, label=arch)
    ax.scatter(
        batch["pred_logS"],
        batch["pred_std"],
        s=90,
        facecolors="none",
        edgecolors="black",
        linewidths=1.2,
        label="EI top 10",
    )
    ax.axvline(target, color="black", ls="--", lw=1, label=f"target logS = {target}")
    ax.set_xlabel("Chemprop ensemble predicted logS")
    ax.set_ylabel("Ensemble std (uncertainty)")
    ax.set_title("Expected-improvement selection")
    ax.legend(frameon=False, fontsize=6, loc="best")
    fig.tight_layout()
    fig.savefig(root / "results/figures/active_learning_ei.png", dpi=180)
    plt.close(fig)

    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    show = batch[["ID", "architecture", "pred_logS", "pred_std", "expected_improvement", "release_score", "synth_score"]].copy()
    for c in ["pred_logS", "pred_std", "expected_improvement", "release_score", "synth_score"]:
        show[c] = show[c].map(lambda x: f"{x:.3f}")

    lines = [
        "# Active-learning batch (expected improvement)",
        "",
        "## Why",
        "",
        "Batch 1 is a **calibration batch with controls**: it tells us whether the assay works",
        "and whether the model's ranking is useful. Once batch 1 is measured, batch 2 should",
        "maximize **information gain per experiment**, not just predicted performance.",
        "",
        "## Acquisition",
        "",
        f"`EI = sigma · (z · Φ(z) + φ(z))`, where `z = (μ − {target}) / sigma`, μ = Chemprop predicted logS, sigma = ensemble std.",
        "",
        f"Target logS = {target} (≈ 0.08 mg/mL for MW 800).",
        "",
        "## EI top 10",
        "",
        table_md(show, list(show.columns)),
        "",
        "## How to use",
        "",
        "- **Batch 1 (now):** controls + AI-top + PEG series (see `reports/high_precision_screening.md`).",
        "- **Batch 2 (after batch 1):** EI top candidates, chosen to reduce uncertainty around the decision boundary.",
        "- **Diversity:** at most 2 per architecture, so the batch does not collapse onto one linker family.",
        "- **Decision:** update the model with batch 1 labels, recompute EI, then synthesize batch 2.",
        "",
        "## Caveats",
        "",
        "- EI uses the ensemble std as uncertainty; it is not calibrated on conjugates.",
        "- The target logS is a project choice; if the target is 0.5 mg/mL, change it and rerun.",
        "- EI is only meaningful after batch 1 provides at least a few experimental labels.",
        "",
        "## Files",
        "",
        "- `results/metrics/active_learning_candidates.csv`",
        "- `results/figures/active_learning_ei.png`",
    ]
    (root / "reports/active_learning_batch.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"Target logS: {target}")
    print("\nEI top 10:")
    print(batch[["ID", "architecture", "pred_logS", "pred_std", "expected_improvement", "release_score", "synth_score"]].round(3).to_string(index=False))
    print("\nWrote reports/active_learning_batch.md")


if __name__ == "__main__":
    main()
