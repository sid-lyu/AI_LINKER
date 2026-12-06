#!/usr/bin/env python3
"""Test oracle distillation: can a cheap surrogate trained on a small seed set
recover the expensive oracle's top-K on the rest of the library?

This mirrors the Deep Docking / HASTEN recall experiment:
    1. sample a small seed set
    2. "run the oracle" only on the seed
    3. train a cheap model on (cheap descriptors -> oracle score)
    4. use it to rank the held-out library
    5. measure recall of the held-out oracle top-K

Inputs:
    results/metrics/expanded_scored.csv
    data/processed/expanded_descriptor_features.csv

Outputs:
    results/metrics/distill_recall_metrics.csv
    results/figures/distill_recall.png
    reports/distill_recall_report.md

Run:
    python scripts/12_distill_recall.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from xgboost import XGBRegressor

from importlib.util import module_from_spec, spec_from_file_location

_spec = spec_from_file_location("desc_baseline", Path(__file__).with_name("02_train_descriptor_baseline.py"))
_desc = module_from_spec(_spec)
_spec.loader.exec_module(_desc)
DESCRIPTORS = list(_desc.DESCRIPTORS)


def recall_at_k(scores: np.ndarray, oracle: np.ndarray, k: int) -> float:
    top_oracle = set(np.argsort(-oracle)[:k])
    top_pred = set(np.argsort(-scores)[:k])
    return len(top_oracle & top_pred) / k


def main() -> None:
    root = Path(".")
    scored = pd.read_csv(root / "results/metrics/expanded_scored.csv")
    feats = pd.read_csv(root / "data/processed/expanded_descriptor_features.csv")
    if not (scored["ID"].equals(feats["ID"])):
        raise ValueError("Feature table and scored library are not aligned")

    X = feats[DESCRIPTORS].replace([np.inf, -np.inf], np.nan)
    med = X.median()
    X = X.fillna(med).fillna(0.0).values.astype(np.float64)
    lo = np.nanpercentile(X, 0.1, axis=0)
    hi = np.nanpercentile(X, 99.9, axis=0)
    X = np.clip(X, lo, hi)

    n = len(scored)
    targets = {
        "composite": scored["oracle_composite"].values,
        "logS": scored["oracle_logS"].values,
    }
    # Cheap global baselines already computed in 11.
    cheap = {
        "rules": scored["rules_score"].values,
        "global_surrogate": scored["pred_xgb"].values,
        "hybrid": scored["hybrid_score"].values,
    }

    seed_fracs = [0.01, 0.025, 0.05, 0.10, 0.20]
    budget_fracs = [0.01, 0.025, 0.05, 0.10]
    repeats = 5
    rows = []

    for target_name, y in targets.items():
        for seed_frac in seed_fracs:
            n_seed = max(20, int(round(seed_frac * n)))
            for rep in range(repeats):
                rng = np.random.default_rng(1000 + rep)
                seed_idx = rng.choice(n, size=n_seed, replace=False)
                held_mask = np.ones(n, dtype=bool)
                held_mask[seed_idx] = False
                held_idx = np.where(held_mask)[0]
                n_held = len(held_idx)

                # Distilled surrogate: cheap descriptors -> oracle score
                model = XGBRegressor(
                    n_estimators=300,
                    max_depth=3,
                    learning_rate=0.05,
                    subsample=0.85,
                    colsample_bytree=0.8,
                    reg_lambda=1.0,
                    random_state=rep,
                    n_jobs=-1,
                    tree_method="hist",
                )
                model.fit(X[seed_idx], y[seed_idx])
                pred_held = model.predict(X[held_idx])
                oracle_held = y[held_idx]

                # Random baseline
                random_scores = rng.random(n_held)
                for budget_frac in budget_fracs:
                    k = max(1, int(round(budget_frac * n_held)))
                    rows.append(
                        {
                            "target": target_name,
                            "seed_frac": seed_frac,
                            "budget_frac": budget_frac,
                            "repeat": rep,
                            "channel": "random",
                            "k": k,
                            "recall": recall_at_k(random_scores, oracle_held, k),
                        }
                    )
                    rows.append(
                        {
                            "target": target_name,
                            "seed_frac": seed_frac,
                            "budget_frac": budget_frac,
                            "repeat": rep,
                            "channel": "distilled_surrogate",
                            "k": k,
                            "recall": recall_at_k(pred_held, oracle_held, k),
                        }
                    )
                    # Cheap global channels evaluated on the same held-out set
                    for name, arr in cheap.items():
                        rows.append(
                            {
                                "target": target_name,
                                "seed_frac": seed_frac,
                                "budget_frac": budget_frac,
                                "repeat": rep,
                                "channel": name,
                                "k": k,
                                "recall": recall_at_k(arr[held_idx], oracle_held, k),
                            }
                        )

    metrics = pd.DataFrame(rows)
    metrics["enrichment_factor"] = metrics["recall"] / metrics["budget_frac"]
    metrics.to_csv(root / "results/metrics/distill_recall_metrics.csv", index=False)

    summary = (
        metrics.groupby(["target", "seed_frac", "budget_frac", "channel"], as_index=False)
        .agg(recall_mean=("recall", "mean"), recall_std=("recall", "std"), ef=("enrichment_factor", "mean"))
    )
    summary.to_csv(root / "results/metrics/distill_recall_summary.csv", index=False)

    # Figure: composite target, distilled vs rules vs random
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), sharey=True)
    for ax, seed_frac in zip(axes, [0.05, 0.10]):
        sub = summary[(summary.target == "composite") & (summary.seed_frac == seed_frac)]
        for channel, color, marker in [
            ("distilled_surrogate", "#000000", "o"),
            ("rules", "#4C78A8", "s"),
            ("hybrid", "#54A24B", "^"),
            ("global_surrogate", "#F58518", "D"),
            ("random", "#999999", "x"),
        ]:
            s = sub[sub.channel == channel].sort_values("budget_frac")
            if s.empty:
                continue
            ax.errorbar(
                s["budget_frac"] * 100,
                s["recall_mean"],
                yerr=s["recall_std"].fillna(0),
                marker=marker,
                ms=4,
                lw=1.6,
                capsize=2,
                color=color,
                label=channel,
            )
        ax.set_xlabel("Fraction of held-out library evaluated (%)")
        ax.set_ylabel("Recall of held-out oracle top-K")
        ax.set_title(f"Seed = {seed_frac*100:.1f}% of library")
        ax.set_ylim(0, 1.02)
        ax.grid(alpha=0.25)
    axes[1].legend(frameon=False, fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(root / "results/figures/distill_recall.png", dpi=180)
    plt.close(fig)

    # Report table: composite target, best budgets
    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    show = summary[summary.target == "composite"].copy()
    show["seed_frac"] = (show["seed_frac"] * 100).map(lambda x: f"{x:.1f}%")
    show["budget_frac"] = (show["budget_frac"] * 100).map(lambda x: f"{x:.1f}%")
    show["recall_mean"] = show["recall_mean"].map(lambda x: f"{x:.3f}")
    show["recall_std"] = show["recall_std"].fillna(0).map(lambda x: f"{x:.3f}")
    show["ef"] = show["ef"].map(lambda x: f"{x:.1f}")
    show = show[["seed_frac", "budget_frac", "channel", "recall_mean", "recall_std", "ef"]]

    lines = [
        "# Oracle distillation for recall",
        "",
        "This experiment asks whether a cheap surrogate trained on a **small seed set**",
        "can recover the expensive oracle's top-K on the rest of the library.",
        "It mirrors the Deep Docking / HASTEN recall setup.",
        "",
        "## Design",
        "",
        f"- Library: {n:,} expanded conjugates.",
        "- Oracle: Chemprop ensemble composite (or logS-only).",
        "- Seed fractions: 1%, 2.5%, 5%, 10%, 20%.",
        "- Cheap model: XGBoost on 30 RDKit descriptors; target = oracle score.",
        f"- Repeats: {repeats} random seeds; mean ± std reported.",
        "- Held-out oracle top-K is computed only on the held-out set.",
        "",
        "## Composite-oracle results",
        "",
        table_md(show, list(show.columns)),
        "",
        "## Interpretation",
        "",
        "- If the distilled surrogate approaches the oracle recall, the cascade can run the GNN on a small seed and use the cheap model for the rest.",
        "- The seed size controls the trade-off: too small and the surrogate overfits; large enough and it captures the oracle's ranking.",
        "- The rules and global-surrogate channels are trained/defined without any oracle labels; they are the cold-start baselines.",
        "- Compare the distilled surrogate to the global surrogate to see the value of **in-domain oracle labels**.",
        "",
        "## Caveats",
        "",
        "- The oracle is a Chemprop ensemble trained on small molecules, not experimental truth.",
        "- The descriptors are 2D and may not capture linker conformation/release chemistry.",
        "- This is a silver-oracle experiment; prospective wet-lab validation is required.",
        "",
        "## Files",
        "",
        "- `results/metrics/distill_recall_metrics.csv`",
        "- `results/metrics/distill_recall_summary.csv`",
        "- `results/figures/distill_recall.png`",
    ]
    (root / "reports/distill_recall_report.md").write_text("\n".join(lines), encoding="utf-8")

    print("\nComposite oracle: distilled surrogate recall")
    pivot = summary[summary.target == "composite"].pivot_table(
        index=["seed_frac", "channel"], columns="budget_frac", values="recall_mean"
    )
    print(pivot.round(3).to_string())
    print("\nWrote reports/distill_recall_report.md")


if __name__ == "__main__":
    main()
