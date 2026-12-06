#!/usr/bin/env python3
"""Prototype a recall–rank cascade on the expanded conjugate library.

The expensive "oracle" is the 5-model Chemprop ensemble trained on AqSolDB.
The recall stage uses only cheap signals:

    rules        physicochemical / release / synthesizability heuristics
    surrogate    30 RDKit descriptors + XGBoost trained on AqSolDB
    similarity   Morgan fingerprint similarity to the 207 pilot conjugates
    module       linker-only fingerprint similarity to pilot linkers
    diversity    scaffold-stratified selection
    rrf          reciprocal-rank fusion of rules + surrogate + similarity + module
    union        top-K/4 from each channel, then RRF

For each budget K (1%, 2.5%, 5%, 10% of the library) we measure how much of the
oracle top-K is recovered.  This is a *silver-oracle* evaluation: it measures
agreement with the expensive model, not with experiment.

Outputs:
    results/metrics/recall_cascade_metrics.csv
    results/metrics/recall_cascade_selected.csv
    results/figures/recall_vs_budget.png
    results/figures/recall_bar_k200.png
    results/figures/recall_score_correlation.png
    results/figures/recall_architecture_composition.png
    reports/recall_rank_prototype.md

Run:
    python scripts/11_recall_rank_cascade.py
"""

from __future__ import annotations

from pathlib import Path

import joblib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr

RDLogger.DisableLog("rdApp.*")

# Reuse the descriptor definitions from the baseline script.
from importlib.util import module_from_spec, spec_from_file_location

_spec = spec_from_file_location("desc_baseline", Path(__file__).with_name("02_train_descriptor_baseline.py"))
_desc = module_from_spec(_spec)
_spec.loader.exec_module(_desc)
DESCRIPTORS = _desc.DESCRIPTORS
descriptor_row = _desc.descriptor_row

# Release heuristics used in the pilot ranking.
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


def max_tanimoto(query_fps, reference_fps):
    out = []
    for fp in query_fps:
        if fp is None:
            out.append(np.nan)
            continue
        sims = DataStructs.BulkTanimotoSimilarity(fp, reference_fps)
        out.append(float(max(sims)) if sims else np.nan)
    return np.array(out)


def scaffold_key(smiles: str) -> str:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return "INVALID"
    try:
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    except Exception:
        scaf = ""
    return scaf if scaf else f"ACYCLIC::{smiles}"


def select_by_score(df: pd.DataFrame, score_col: str, k: int, mask: pd.Series) -> list[int]:
    """Top-k by score among mask; fill from the rest if the mask is too small."""
    sub = df[mask].sort_values(score_col, ascending=False)
    idx = list(sub.index[:k])
    if len(idx) < k:
        rest = df.drop(index=idx).sort_values(score_col, ascending=False)
        idx += list(rest.index[: k - len(idx)])
    return idx[:k]


def select_diverse(df: pd.DataFrame, k: int, mask: pd.Series) -> list[int]:
    """Round-robin one molecule per linker scaffold, then fill by rules score."""
    sub = df[mask].sort_values("rules_score", ascending=False)
    selected: list[int] = []
    taken: dict[str, int] = {}
    groups = {g: list(x.index) for g, x in sub.groupby("linker_scaffold", sort=False)}
    order = sorted(groups, key=lambda g: df.loc[groups[g][0], "rules_score"], reverse=True)
    while len(selected) < k:
        added = False
        for g in order:
            pos = taken.get(g, 0)
            if pos < len(groups[g]):
                selected.append(groups[g][pos])
                taken[g] = pos + 1
                added = True
                if len(selected) >= k:
                    break
        if not added:
            break
    if len(selected) < k:
        rest = df.drop(index=selected).sort_values("rules_score", ascending=False)
        selected += list(rest.index[: k - len(selected)])
    return selected[:k]


def rrf_select(df: pd.DataFrame, channels: list[str], k: int, mask: pd.Series) -> list[int]:
    """Reciprocal-rank fusion over channel scores; select top-k among mask."""
    ranks = pd.DataFrame(index=df.index)
    for col in channels:
        ranks[col] = df[col].rank(ascending=False, method="average")
    rrf = sum(1.0 / (60.0 + ranks[col]) for col in channels)
    df["rrf_score"] = rrf
    return select_by_score(df, "rrf_score", k, mask)


def main() -> None:
    root = Path(".")
    lib = pd.read_csv(root / "data/processed/expanded_conjugates.csv")
    pred = pd.read_csv(root / "results/predictions/expanded_conjugates_ensemble.csv")
    pred = pred.rename(columns={"logS": "pred_logS", "logS_unc": "pred_var"})
    df = lib.merge(pred[["ID", "pred_logS", "pred_var"]], on="ID", how="left", validate="one_to_one")
    if df[["pred_logS", "pred_var"]].isna().any().any():
        raise ValueError("Missing ensemble predictions")

    n = len(df)
    df["pred_std"] = np.sqrt(df["pred_var"].clip(lower=0))
    df["release_score"] = (
        df["msa2_linkage"].map(MSA2_RELEASE) * 0.5
        + df["sn38_linkage"].map(SN38_RELEASE) * 0.5
    )
    df["linker_scaffold"] = df["linker"].map(scaffold_key)

    # ------------------------------------------------------------------
    # Oracle: expensive Chemprop ensemble + multi-objective composite
    # ------------------------------------------------------------------
    df["sol_z"] = zscore(df["pred_logS"])
    df["release_z"] = zscore(df["release_score"])
    df["polarity_z"] = zscore(df["TPSA"])
    df["lipo_z"] = zscore(-df["cLogP"])
    df["synth_z"] = zscore(df["synth_score"])
    df["unc_z"] = zscore(-df["pred_std"])
    df["oracle_composite"] = (
        0.30 * df["sol_z"]
        + 0.25 * df["release_z"]
        + 0.15 * df["polarity_z"]
        + 0.10 * df["lipo_z"]
        + 0.10 * df["synth_z"]
        + 0.10 * df["unc_z"]
    )
    df["oracle_logS"] = df["pred_logS"]

    # ------------------------------------------------------------------
    # Cheap channel 1: XGBoost on RDKit descriptors (trained on AqSolDB)
    # ------------------------------------------------------------------
    print("Computing descriptors for the expanded library...")
    feat_rows = [descriptor_row(s) for s in df["SMILES"].astype(str)]
    feats = pd.DataFrame(feat_rows).replace([np.inf, -np.inf], np.nan)
    pd.concat([df[["ID", "SMILES"]].reset_index(drop=True), feats], axis=1).to_csv(
        root / "data/processed/expanded_descriptor_features.csv", index=False
    )

    feat_train = pd.read_csv(root / "data/processed/descriptor_features.csv")
    train_mask = feat_train["split"] == "train"
    medians = feat_train.loc[train_mask, list(DESCRIPTORS)].median()
    lower = np.nanpercentile(feat_train.loc[train_mask, list(DESCRIPTORS)].values, 0.1, axis=0)
    upper = np.nanpercentile(feat_train.loc[train_mask, list(DESCRIPTORS)].values, 99.9, axis=0)
    X = feats[list(DESCRIPTORS)].fillna(medians).fillna(0.0).values.astype(np.float64)
    X = np.clip(X, lower, upper)
    xgb = joblib.load(root / "models/descriptor_xgb.joblib")
    df["pred_xgb"] = np.clip(xgb.predict(X), -12.0, 3.0)

    # ------------------------------------------------------------------
    # Cheap channel 2: rules (physchem + release + synthesizability)
    # ------------------------------------------------------------------
    df["rules_score"] = (
        0.40 * zscore(df["TPSA"])
        + 0.30 * zscore(df["synth_score"])
        + 0.20 * zscore(df["release_score"])
        + 0.10 * zscore(-df["cLogP"])
    )
    df["hybrid_score"] = (
        0.50 * zscore(df["pred_xgb"])
        + 0.20 * zscore(df["TPSA"])
        + 0.15 * zscore(df["synth_score"])
        + 0.15 * zscore(df["release_score"])
        - 0.10 * zscore(df["cLogP"])
    )

    # ------------------------------------------------------------------
    # Cheap channel 3: similarity to the 207 pilot conjugates
    # ------------------------------------------------------------------
    print("Computing similarity to the pilot library...")
    pilot = pd.read_csv(root / "data/processed/pilot_conjugates.csv")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    pilot_fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in pilot["SMILES"] if Chem.MolFromSmiles(s)]
    df["similarity_pilot"] = max_tanimoto([gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in df["SMILES"]], pilot_fps)

    pilot_linkers = sorted(set(pilot["linker"].astype(str)))
    pilot_linker_fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in pilot_linkers if Chem.MolFromSmiles(s)]
    linker_fp_cache = {}
    for smi in df["linker"].astype(str).unique():
        mol = Chem.MolFromSmiles(smi)
        linker_fp_cache[smi] = gen.GetFingerprint(mol) if mol is not None else None
    df["similarity_linker"] = max_tanimoto([linker_fp_cache[s] for s in df["linker"].astype(str)], pilot_linker_fps)
    df["similarity_combined"] = 0.5 * zscore(df["similarity_pilot"]) + 0.5 * zscore(df["similarity_linker"])

    # ------------------------------------------------------------------
    # Hard filter (applied to every non-random channel)
    # ------------------------------------------------------------------
    mask = (
        (df["MW"] <= 1100)
        & (df["cLogP"] <= 8.5)
        & (df["TPSA"] >= 150)
        & (df["HBD"] <= 8)
        & (df["HBA"] <= 25)
        & (df["RotBonds"] <= 30)
        & (df["synth_score"] >= 0.25)
    )
    print(f"Hard filter pass: {mask.mean()*100:.1f}% ({mask.sum()}/{n})")
    df["passes_hard_filter"] = mask
    df.to_csv(root / "results/metrics/expanded_scored.csv", index=False)

    # ------------------------------------------------------------------
    # Evaluate recall at several budgets
    # ------------------------------------------------------------------
    budgets = [int(round(n * f)) for f in [0.01, 0.025, 0.05, 0.10]]
    budgets = sorted(set(budgets))
    channels = {
        "random_all": None,
        "random_filtered": None,
        "rules": "rules_score",
        "surrogate": "pred_xgb",
        "hybrid": "hybrid_score",
        "similarity_pilot": "similarity_pilot",
        "similarity_linker": "similarity_linker",
        "similarity_combined": "similarity_combined",
        "rrf": None,
        "union": None,
        "diversity": None,
    }

    metrics_rows = []
    selected_rows = []
    rng = np.random.default_rng(42)

    for oracle_name in ["oracle_composite", "oracle_logS"]:
        oracle_top_by_k = {
            k: set(df.sort_values(oracle_name, ascending=False).head(k).index) for k in budgets
        }
        for k in budgets:
            oracle_top = oracle_top_by_k[k]
            for channel_name, col in channels.items():
                if channel_name == "random_all":
                    sel = list(rng.choice(df.index, size=k, replace=False))
                elif channel_name == "random_filtered":
                    sel = list(rng.choice(df.index[mask], size=k, replace=False))
                elif channel_name == "rrf":
                    sel = rrf_select(df, ["rules_score", "pred_xgb", "similarity_pilot", "similarity_linker"], k, mask)
                elif channel_name == "union":
                    sel = []
                    per = max(1, k // 4)
                    for c in ["rules_score", "pred_xgb", "similarity_pilot", "similarity_linker"]:
                        sel += list(df[mask].sort_values(c, ascending=False).head(per).index)
                    sel = list(dict.fromkeys(sel))
                    if len(sel) < k:
                        rest = df.drop(index=sel).sort_values("hybrid_score", ascending=False)
                        sel += list(rest.index[: k - len(sel)])
                    sel = sel[:k]
                elif channel_name == "diversity":
                    sel = select_diverse(df, k, mask)
                else:
                    sel = select_by_score(df, col, k, mask)

                hits = len(set(sel) & oracle_top)
                recall = hits / k
                ef = recall / (k / n)
                metrics_rows.append(
                    {
                        "oracle": oracle_name,
                        "budget_k": k,
                        "budget_frac": k / n,
                        "channel": channel_name,
                        "hits": hits,
                        "recall": recall,
                        "enrichment_factor": ef,
                        "n_selected": len(sel),
                        "filter_pass_rate": float(mask.mean()),
                        "oracle_topk_filter_pass": float(df.loc[list(oracle_top), "passes_hard_filter"].mean()),
                    }
                )
                for rank, idx in enumerate(sel, start=1):
                    selected_rows.append(
                        {
                            "oracle": oracle_name,
                            "budget_k": k,
                            "channel": channel_name,
                            "rank": rank,
                            "ID": df.loc[idx, "ID"],
                            "architecture": df.loc[idx, "architecture"],
                            "is_oracle_topk": idx in oracle_top,
                        }
                    )

    metrics = pd.DataFrame(metrics_rows)
    metrics.to_csv(root / "results/metrics/recall_cascade_metrics.csv", index=False)
    pd.DataFrame(selected_rows).to_csv(root / "results/metrics/recall_cascade_selected.csv", index=False)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    focus = [
        "random_all",
        "random_filtered",
        "rules",
        "surrogate",
        "hybrid",
        "similarity_pilot",
        "similarity_combined",
        "rrf",
        "union",
        "diversity",
    ]
    colors = {
        "random_all": "#999999",
        "random_filtered": "#666666",
        "rules": "#4C78A8",
        "surrogate": "#F58518",
        "hybrid": "#54A24B",
        "similarity_pilot": "#E45756",
        "similarity_combined": "#B279A2",
        "rrf": "#000000",
        "union": "#72B7B2",
        "diversity": "#8C6D31",
    }

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, oracle_name, title in [
        (axes[0], "oracle_composite", "Composite oracle"),
        (axes[1], "oracle_logS", "Solubility-only oracle"),
    ]:
        sub = metrics[metrics.oracle == oracle_name]
        for ch in focus:
            s = sub[sub.channel == ch].sort_values("budget_k")
            if s.empty:
                continue
            ax.plot(
                s["budget_frac"] * 100,
                s["recall"],
                marker="o",
                ms=4,
                lw=1.8 if ch in {"rrf", "union", "hybrid"} else 1.2,
                color=colors[ch],
                label=ch,
            )
        ax.set_xlabel("Fraction of library evaluated (%)")
        ax.set_ylabel(f"Recall of oracle top-K")
        ax.set_title(title)
        ax.set_ylim(0, 1.02)
        ax.grid(alpha=0.25)
    axes[1].legend(frameon=False, fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(root / "results/figures/recall_vs_budget.png", dpi=180)
    plt.close(fig)

    k_bar = budgets[1] if len(budgets) > 1 else budgets[0]
    sub = metrics[(metrics.oracle == "oracle_composite") & (metrics.budget_k == k_bar)]
    sub = sub.set_index("channel").reindex(focus).dropna(subset=["recall"])
    fig, ax = plt.subplots(figsize=(9, 4.4))
    ax.bar(range(len(sub)), sub["recall"], color=[colors[c] for c in sub.index])
    ax.axhline(k_bar / n, color="black", ls="--", lw=1, label="random expectation")
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels(sub.index, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel(f"Recall of oracle top-{k_bar}")
    ax.set_title(f"Recall at {k_bar/n*100:.1f}% budget (composite oracle)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(root / "results/figures/recall_bar_k200.png", dpi=180)
    plt.close(fig)

    rho_comp = spearmanr(df["hybrid_score"], df["oracle_composite"]).correlation
    rho_sol = spearmanr(df["pred_xgb"], df["oracle_logS"]).correlation
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    axes[0].hexbin(df["pred_xgb"], df["oracle_logS"], gridsize=45, cmap="Blues", mincnt=1)
    axes[0].set_xlabel("XGBoost predicted logS (cheap)")
    axes[0].set_ylabel("Chemprop ensemble predicted logS (oracle)")
    axes[0].set_title(f"Surrogate vs oracle logS (Spearman={rho_sol:.2f})")
    axes[1].hexbin(df["hybrid_score"], df["oracle_composite"], gridsize=45, cmap="Greens", mincnt=1)
    axes[1].set_xlabel("Hybrid cheap score")
    axes[1].set_ylabel("Composite oracle score")
    axes[1].set_title(f"Hybrid vs composite oracle (Spearman={rho_comp:.2f})")
    fig.tight_layout()
    fig.savefig(root / "results/figures/recall_score_correlation.png", dpi=180)
    plt.close(fig)

    # Architecture composition at the bar budget
    top_oracle = df.sort_values("oracle_composite", ascending=False).head(k_bar)
    selected_hybrid = df.loc[select_by_score(df, "hybrid_score", k_bar, mask)]
    selected_rrf = df.loc[rrf_select(df, ["rules_score", "pred_xgb", "similarity_pilot", "similarity_linker"], k_bar, mask)]
    comp = pd.DataFrame(
        {
            "oracle_top": top_oracle["architecture"].value_counts(),
            "hybrid_top": selected_hybrid["architecture"].value_counts(),
            "rrf_top": selected_rrf["architecture"].value_counts(),
        }
    ).reindex(ARCH_ORDER).fillna(0)
    comp = comp.div(comp.sum(axis=0), axis=1) * 100
    fig, ax = plt.subplots(figsize=(8, 4.4))
    bottom = np.zeros(comp.shape[1])
    for arch in ARCH_ORDER:
        ax.bar(comp.columns, comp.loc[arch], bottom=bottom, color=ARCH_COLORS[arch], label=arch)
        bottom += comp.loc[arch].values
    ax.set_ylabel("Architecture share (%)")
    ax.set_title(f"Architecture composition at K={k_bar}")
    ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(root / "results/figures/recall_architecture_composition.png", dpi=180)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    show = metrics[metrics.oracle == "oracle_composite"].copy()
    show["budget_frac"] = (show["budget_frac"] * 100).map(lambda x: f"{x:.1f}%")
    for col in ["recall", "enrichment_factor", "filter_pass_rate", "oracle_topk_filter_pass"]:
        show[col] = show[col].map(lambda x: f"{x:.3f}")
    show = show[["budget_k", "budget_frac", "channel", "hits", "recall", "enrichment_factor", "oracle_topk_filter_pass"]]

    lines = [
        "# Recall–rank cascade prototype",
        "",
        "## What this tests",
        "",
        "The expensive oracle is the 5-model Chemprop ensemble trained on AqSolDB.",
        "The recall stage is a set of cheap signals that must recover the oracle top-K",
        "while evaluating only a small fraction of the library. This is a **silver-oracle**",
        "evaluation: it measures agreement with the expensive model, not experimental truth.",
        "",
        "## Library",
        "",
        f"- **{n:,} unique MSA-2–linker–SN38 conjugates** assembled from 30 bivalent spacer fragments.",
        f"- Architectures: { {k: int(v) for k, v in df['architecture'].value_counts().items()} }",
        f"- MW: {df['MW'].min():.1f}–{df['MW'].max():.1f}",
        f"- cLogP: {df['cLogP'].min():.2f}–{df['cLogP'].max():.2f}",
        f"- TPSA: {df['TPSA'].min():.1f}–{df['TPSA'].max():.1f}",
        f"- Hard-filter pass rate: {mask.mean()*100:.1f}%",
        "",
        "## Cheap channels",
        "",
        "- **rules**: TPSA (40%), synthesizability (30%), release heuristic (20%), low cLogP (10%).",
        "- **surrogate**: XGBoost on 30 RDKit descriptors, trained on AqSolDB (9,980 small molecules; the 22,901 merged set is not used here).",
        "- **hybrid**: 50% surrogate + 20% TPSA + 15% synth + 15% release − 10% cLogP.",
        "- **similarity_pilot**: max Morgan Tanimoto to the 207 pilot conjugates.",
        "- **similarity_linker**: linker-only Morgan similarity to the pilot linkers.",
        "- **similarity_combined**: mean of the two similarity z-scores.",
        "- **rrf**: reciprocal-rank fusion of rules + surrogate + similarity_pilot + similarity_linker.",
        "- **union**: top-K/4 from each of the four channels, then fill by hybrid score.",
        "- **diversity**: round-robin one molecule per linker scaffold, then fill by rules score.",
        "",
        "## Recall of the composite oracle",
        "",
        table_md(show, list(show.columns)),
        "",
        "## Correlation with the oracle",
        "",
        f"- XGBoost logS vs Chemprop logS: Spearman **{rho_sol:.3f}**",
        f"- Hybrid score vs composite oracle: Spearman **{rho_comp:.3f}**",
        "",
        "## Interpretation",
        "",
        "- The surrogate is expected to be the strongest single cheap channel because it is trained on the same small-molecule data as the oracle.",
        "- The rules channel encodes the multi-objective prior (polarity, release, synthesizability) and can recover candidates that the surrogate misses.",
        "- Similarity to the pilot library is a **cold-start** signal: it uses only prior conjugate designs, not oracle labels.",
        "- RRF/union should be at least as good as the best single channel; if not, the channels are too correlated or the fusion weights are wrong.",
        "- The diversity channel trades top-K recall for scaffold coverage; it is a **portfolio** channel, not a top-K maximizer.",
        "",
        "## Caveats",
        "",
        "- **Silver oracle, not truth.** The Chemprop ensemble is out-of-domain for conjugates; agreement with it is not evidence of experimental solubility.",
        "- **Prior-library leakage.** The similarity channel uses the 207 pilot conjugates, which were designed from literature-validated linkers. This is legitimate prior knowledge, but it is not a blind test.",
        "- **Heuristic release scores.** Release is a rule, not a measured rate.",
        "- **Hard-filter bias.** The filter removes high-cLogP candidates; the oracle top-K pass rate is reported so the effect is visible.",
        "- **No wet-lab calibration yet.** The next step is to synthesize a small set and measure PBS pH 7.4 solubility/release.",
        "",
        "## Files",
        "",
        "- `data/processed/expanded_conjugates.csv`",
        "- `results/predictions/expanded_conjugates_ensemble.csv`",
        "- `results/metrics/recall_cascade_metrics.csv`",
        "- `results/metrics/recall_cascade_selected.csv`",
        "- `results/figures/recall_vs_budget.png`",
        "- `results/figures/recall_bar_k200.png`",
        "- `results/figures/recall_score_correlation.png`",
        "- `results/figures/recall_architecture_composition.png`",
    ]
    (root / "reports/recall_rank_prototype.md").write_text("\n".join(lines), encoding="utf-8")

    print("\nTop-line results (composite oracle):")
    print(
        metrics[metrics.oracle == "oracle_composite"]
        .pivot_table(index="channel", columns="budget_k", values="recall")
        .round(3)
        .to_string()
    )
    print("\nSpearman: surrogate vs oracle logS =", round(rho_sol, 3))
    print("Spearman: hybrid vs composite oracle =", round(rho_comp, 3))
    print("\nWrote reports/recall_rank_prototype.md")


if __name__ == "__main__":
    main()
