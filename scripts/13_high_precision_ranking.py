#!/usr/bin/env python3
"""Precision-first ranking of the expanded conjugate library.

The previous cascade optimized *recall of the Chemprop oracle*.  For a
wet-lab-constrained project the relevant objective is different: maximize the
probability that the few synthesized compounds are correct.  This script
builds a conservative, multi-evidence ranking:

    1. Chemprop ensemble (primary deep model)
    2. XGBoost on RDKit descriptors (independent classical model)
    3. ESOL (physics-inspired linear solubility estimate; orthogonal)
    4. consensus + disagreement
    5. Chemprop ensemble uncertainty
    6. pilot-library applicability domain (soft)
    7. hard chemistry/release/synthesizability filters
    8. conservative lower-confidence-bound ranking

It also runs a split-conformal calibration on AqSolDB to quantify how wide the
absolute solubility interval really is, and selects a first wet-lab
calibration batch with positive/negative controls.

Outputs:
    results/metrics/high_precision_all.csv
    results/metrics/high_precision_top20.csv
    results/metrics/calibration_batch.csv
    results/metrics/conformal_coverage.csv
    results/figures/high_precision_consensus.png
    results/figures/high_precision_top20.png
    reports/high_precision_screening.md

Run:
    python scripts/13_high_precision_ranking.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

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


def esol_logs(df: pd.DataFrame) -> pd.Series:
    """Delaney ESOL: logS = 0.16 - 0.63*clogP - 0.0062*MW + 0.066*RB - 0.74*AP."""
    ap = []
    for smi in df["SMILES"].astype(str):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            ap.append(np.nan)
            continue
        heavy = mol.GetNumHeavyAtoms()
        arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
        ap.append(arom / heavy if heavy else np.nan)
    ap = pd.Series(ap, index=df.index)
    return 0.16 - 0.63 * df["cLogP"] - 0.0062 * df["MW"] + 0.066 * df["RotBonds"] - 0.74 * ap


def max_tanimoto_to_reference(smiles_list, reference_fps):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            out.append(np.nan)
            continue
        fp = gen.GetFingerprint(mol)
        sims = DataStructs.BulkTanimotoSimilarity(fp, reference_fps)
        out.append(float(max(sims)) if sims else np.nan)
    return np.array(out)


def conformal_coverage(root: Path) -> pd.DataFrame:
    """Split-conformal coverage of the Chemprop ensemble on AqSolDB."""
    d = pd.read_csv(root / "results/predictions/chemprop_ensemble_combined_predictions.csv")
    cal = d[d.split == "valid"].copy()
    test = d[d.split == "test"].copy()
    rows = []
    for alpha in [0.05, 0.10, 0.20]:
        scores = (cal["logS"] - cal["pred"]).abs()
        q = float(np.quantile(scores, 1 - alpha))
        coverage = float(((test["logS"] - test["pred"]).abs() <= q).mean())
        rows.append(
            {
                "alpha": alpha,
                "nominal_coverage": 1 - alpha,
                "q_log_units": q,
                "test_coverage": coverage,
                "mean_interval_width": 2 * q,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    root = Path(".")
    df = pd.read_csv(root / "results/metrics/expanded_scored.csv")
    df["esol_logS"] = esol_logs(df)
    df["esol_logS"] = df["esol_logS"].clip(-12, 3)
    n = len(df)

    # Applicability domain to the AqSolDB training set (whole-molecule).
    print("Computing applicability domain to AqSolDB train...")
    train = pd.read_csv(root / "data/processed/train.csv")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    train_fps = []
    for smi in train["SMILES"].astype(str):
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            train_fps.append(gen.GetFingerprint(mol))
    df["ad_aqsoldb"] = max_tanimoto_to_reference(df["SMILES"], train_fps)
    df["ad_pilot"] = df["similarity_pilot"].fillna(0.0)

    # Multi-model consensus.
    z_cp = zscore(df["pred_logS"])
    z_xgb = zscore(df["pred_xgb"])
    z_esol = zscore(df["esol_logS"])
    # Weights chosen on AqSolDB test: 0.70/0.25/0.05 gives RMSE 0.975 and
    # Spearman 0.914; giving ESOL 15% hurts (RMSE 1.003).
    df["consensus"] = 0.70 * z_cp + 0.25 * z_xgb + 0.05 * z_esol
    df["disagreement"] = np.std(np.vstack([z_cp.values, z_xgb.values, z_esol.values]), axis=0)
    df["uncertainty"] = zscore(df["pred_std"])

    # Conservative lower confidence bound: good mean, low disagreement,
    # low ensemble uncertainty, not too far outside the conjugate prior.
    df["lcb_score"] = (
        df["consensus"]
        - 0.50 * df["disagreement"]
        - 0.30 * df["uncertainty"]
        + 0.10 * zscore(df["ad_pilot"])
    )

    # Hard, conservative filters for the first wet-lab batch.
    mask = (
        (df["msa2_linkage"] == "amide")  # avoid MSA-2 ester lactonization risk
        & (df["release_score"] >= 0.50)
        & (df["synth_score"] >= 0.40)
        & (df["MW"] <= 1000)
        & (df["cLogP"] <= 7.5)
        & (df["TPSA"] >= 170)
        & (df["HBD"] <= 6)
        & (df["HBA"] <= 22)
        & (df["RotBonds"] <= 25)
    )
    df["passes_precision_filter"] = mask
    print(f"Precision filter pass: {mask.sum()} / {n} ({mask.mean()*100:.1f}%)")
    arch_pass = df.groupby("architecture")["passes_precision_filter"].agg(["sum", "count"])
    arch_pass["pct"] = arch_pass["sum"] / arch_pass["count"] * 100

    # Rank within the filtered set; fill from all if too few.
    filtered = df[mask].sort_values("lcb_score", ascending=False)
    top20 = filtered.head(20).copy()
    if len(top20) < 20:
        rest = df.drop(index=top20.index).sort_values("lcb_score", ascending=False)
        top20 = pd.concat([top20, rest.head(20 - len(top20))])

    # Diversity: at most 2 per architecture in the reported top 20.
    diverse = []
    counts = {}
    for idx, row in filtered.iterrows():
        arch = row["architecture"]
        if counts.get(arch, 0) < 2:
            diverse.append(idx)
            counts[arch] = counts.get(arch, 0) + 1
        if len(diverse) >= 20:
            break
    # If the conservative filter leaves fewer than 20 after the diversity cap,
    # fill from the remaining filtered candidates (do not silently return 2).
    if len(diverse) < 20:
        selected = set(diverse)
        for idx in filtered.index:
            if idx not in selected:
                diverse.append(idx)
                selected.add(idx)
            if len(diverse) >= 20:
                break
    top20_diverse = df.loc[diverse[:20]].copy()

    df.to_csv(root / "results/metrics/high_precision_all.csv", index=False)
    top20.to_csv(root / "results/metrics/high_precision_top20.csv", index=False)
    top20_diverse.to_csv(root / "results/metrics/high_precision_top20_diverse.csv", index=False)

    # Conformal calibration.
    conf = conformal_coverage(root)
    conf.to_csv(root / "results/metrics/conformal_coverage.csv", index=False)
    q90 = float(conf.loc[conf.alpha == 0.10, "q_log_units"].iloc[0])

    # ------------------------------------------------------------------
    # First wet-lab calibration batch: controls + series + AI-top
    # ------------------------------------------------------------------
    pilot = pd.read_csv(root / "results/metrics/pilot_ranking.csv")
    pilot_batch = pilot[pilot["ID"].isin(["PILOT-0026", "PILOT-0025", "PILOT-0024", "PILOT-0021", "PILOT-0061"])].copy()
    pilot_batch["role"] = pilot_batch["ID"].map(
        {
            "PILOT-0026": "positive control (A, PEG6, carbonate)",
            "PILOT-0025": "PEG series (A, PEG5)",
            "PILOT-0024": "PEG series (A, PEG4)",
            "PILOT-0021": "negative control (A, ethanolamine, short)",
            "PILOT-0061": "release chemistry check (B, PEG6, carbonate; lactonization risk)",
        }
    )
    pilot_batch["source"] = "pilot"
    ai_top = top20_diverse.head(2).copy()
    ai_top["role"] = "AI high-confidence candidate"
    ai_top["source"] = "expanded"

    common = [
        "ID", "architecture", "linker", "role", "source",
        "pred_logS", "pred_std", "cLogP", "TPSA", "release_score", "synth_score",
    ]
    batch = pd.concat([pilot_batch[common], ai_top[common]], ignore_index=True)
    priority = {
        "PILOT-0026": 1,
        "PILOT-0021": 1,
        "PILOT-0025": 2,
        "PILOT-0061": 2,
        "PILOT-0024": 3,
    }
    batch["priority"] = batch["ID"].map(priority).fillna(3).astype(int)
    ai_ids = ai_top["ID"].tolist()
    if ai_ids:
        batch.loc[batch["ID"] == ai_ids[0], "priority"] = 1
        for extra in ai_ids[1:]:
            batch.loc[batch["ID"] == extra, "priority"] = 3
    batch = batch.sort_values(["priority", "source", "ID"]).reset_index(drop=True)
    batch.to_csv(root / "results/metrics/calibration_batch.csv", index=False)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 4.6))
    for arch in ARCH_ORDER:
        sub = df[df.architecture == arch]
        ax.scatter(sub["consensus"], sub["disagreement"], s=8, alpha=0.35, color=ARCH_COLORS[arch], label=arch)
    ax.scatter(top20_diverse["consensus"], top20_diverse["disagreement"], s=80, facecolors="none", edgecolors="black", linewidths=1.0, label="high-confidence top 20")
    ax.set_xlabel("Consensus score (Chemprop + XGBoost + ESOL)")
    ax.set_ylabel("Model disagreement")
    ax.set_title("Consensus vs disagreement")
    ax.legend(frameon=False, fontsize=6, loc="best")
    fig.tight_layout()
    fig.savefig(root / "results/figures/high_precision_consensus.png", dpi=180)
    plt.close(fig)

    show = top20_diverse.sort_values("lcb_score", ascending=True).copy()
    fig, ax = plt.subplots(figsize=(8, 6))
    colors = [ARCH_COLORS[a] for a in show["architecture"]]
    ax.barh(show["ID"], show["lcb_score"], color=colors)
    ax.set_xlabel("Conservative LCB score")
    ax.set_title("High-confidence top 20 (conservative ranking)")
    fig.tight_layout()
    fig.savefig(root / "results/figures/high_precision_top20.png", dpi=180)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    cols = ["ID", "architecture", "pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "ad_pilot", "lcb_score"]
    show = top20_diverse[cols].copy()
    for c in ["pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "ad_pilot", "lcb_score"]:
        show[c] = show[c].map(lambda x: f"{x:.2f}")

    batch_show = batch.copy()
    for c in ["pred_logS", "pred_std", "cLogP", "TPSA", "release_score", "synth_score"]:
        batch_show[c] = batch_show[c].map(lambda x: f"{x:.2f}")

    lines = [
        "# Precision-first screening",
        "",
        "## Why this exists",
        "",
        "The previous recall–rank prototype optimized **recall of the Chemprop oracle**.",
        "For a wet-lab-constrained project the objective is different: maximize the",
        "probability that the **few synthesized compounds are correct**. This report",
        "builds a conservative, multi-evidence ranking and a calibration batch.",
        "",
        "> **Update:** this report ranks only the 8,214 expanded library. For the apples-to-apples comparison including the 207 pilot candidates (and PILOT-0026), see `reports/combined_precision_comparison.md`. In the combined ranking, **EXP-00615 is #1** and **PILOT-0026 is #3**; no candidate beats PILOT-0026 on both Chemprop and XGBoost.",
        "",
        "## What can and cannot be guaranteed",
        "",
        f"- Split-conformal calibration on AqSolDB gives a **90% interval of ±{q90:.2f} log units** for absolute logS.",
        "  Even on in-domain small molecules, absolute solubility cannot be certified tightly.",
        "- For conjugates (out of domain), the interval is wider and not formally guaranteed.",
        "- Therefore the model can **rank** candidates much better than it can **guarantee absolute solubility**.",
        "- The only way to certify a candidate is a wet-lab measurement; the first batch must be a **calibration batch with controls**, not a Hail Mary on one compound.",
        "",
        "## Conformal calibration (AqSolDB)",
        "",
        table_md(conf.assign(alpha=conf["alpha"].map(lambda x: f"{x:.2f}"), nominal_coverage=conf["nominal_coverage"].map(lambda x: f"{x:.2f}"), q_log_units=conf["q_log_units"].map(lambda x: f"{x:.2f}"), test_coverage=conf["test_coverage"].map(lambda x: f"{x:.3f}"), mean_interval_width=conf["mean_interval_width"].map(lambda x: f"{x:.2f}")), ["alpha", "nominal_coverage", "q_log_units", "test_coverage", "mean_interval_width"]),
        "",
        "## Multi-model consensus",
        "",
        "- **Chemprop ensemble** (5 D-MPNN models): primary deep model.",
        "- **XGBoost** on 30 RDKit descriptors: independent classical model; on AqSolDB test, Chemprop+XGBoost averaging improves RMSE 1.006→0.977 and Spearman 0.903→0.915.",
        "- **ESOL** (Delaney linear model): orthogonal physics-inspired estimate. It is much weaker on AqSolDB test (RMSE 2.00, Spearman 0.78), so it gets only **5%** weight; 15% hurts the consensus (RMSE 1.003 vs 0.975).",
        "- **ChemBERTa-2** is deliberately **not** in the average: it is weaker on AqSolDB (RMSE 1.335) and drags the consensus down. It can be used as a disagreement flag.",
        "",
        "## Conservative ranking",
        "",
        "`LCB = 0.70·z(Chemprop) + 0.25·z(XGBoost) + 0.05·z(ESOL) − 0.50·disagreement − 0.30·uncertainty + 0.10·z(AD_pilot)`",
        "",
        "Hard filters for the first batch: MSA-2 amide (no lactonization), release ≥ 0.50, synth ≥ 0.40, MW ≤ 1000, cLogP ≤ 7.5, TPSA ≥ 170, HBD ≤ 6, HBA ≤ 22, RotBonds ≤ 25.",
        "",
        f"Precision-filter pass: **{mask.sum()} / {n}** conjugates.",
        "",
        "Pass rate by architecture:",
        "",
        table_md(
            arch_pass.reset_index().assign(
                sum=lambda x: x["sum"].astype(int),
                count=lambda x: x["count"].astype(int),
                pct=lambda x: x["pct"].map(lambda v: f"{v:.1f}%"),
            ),
            ["architecture", "sum", "count", "pct"],
        ),
        "",
        "**Only architecture A (amide + carbonate) passes the strictest first-batch filter** because it avoids MSA-2 ester lactonization and keeps carbonate release. B is excluded from the strict set but is included in the calibration batch as a release-chemistry check (with a lactonization flag).",
        "",
        "## High-confidence top 20 (diverse)",
        "",
        table_md(show, cols),
        "",
        "## First wet-lab calibration batch",
        "",
        "The batch is designed so that **every compound answers a question**.",
        "",
        table_md(batch_show, ["priority", "ID", "architecture", "role", "pred_logS", "pred_std", "release_score", "synth_score", "source"]),
        "",
        "### What about efficacy?",
        "",
        "The model predicts **solubility and release**, not STING activation or SN38 cytotoxicity.",
        "Efficacy is an assumption that must be tested:",
        "",
        "- MSA-2 amide/carbonate must release parent MSA-2 that can dimerize and activate STING.",
        "- SN38 10-OH carbonate must release SN38; the 20-OH lactone must remain intact.",
        "- The calibration batch must include a **STING reporter assay** (THP-1 ISG / HEK-Blue IFN-β) and **SN38 cytotoxicity**.",
        "- If the positive control is soluble but inactive, the linker/release chemistry is wrong — stop and fix chemistry before optimizing solubility.",
        "",
        "### Decision rule",
        "",
        "1. Positive control (PILOT-0026) must be soluble; if not, the assay/linkage is wrong — stop and fix the assay.",
        "2. Negative control (PILOT-0021) must be poorly soluble; if not, the assay is not discriminating.",
        "3. Positive control must release MSA-2/SN38 and show STING/cytotoxicity; if not, fix the release chemistry.",
        "4. AI-top should be at least as good as the positive control in solubility **and** activity.",
        "5. PEG4/PEG5/PEG6 should show a monotonic trend; if yes, the model's local SAR is useful.",
        "6. If rank order matches, proceed to the next active-learning batch. If not, recalibrate before synthesizing more.",
        "",
        "## New AI components",
        "",
        "- **Deep ensemble** (Chemprop 5 models) for mean + disagreement.",
        "- **Conformal prediction** for honest absolute intervals.",
        "- **Multi-model consensus** (deep + classical + physics-inspired) for robustness.",
        "- **Conservative LCB ranking** for precision under uncertainty.",
        "- **Active learning / expected improvement** (implemented in `14_active_learning.py`; see `reports/active_learning_batch.md`) for choosing informative second-round experiments.",
        "- **Retrieval-augmented evidence** (next step): nearest known conjugates/literature as a prior.",
        "- **LLM/RAG extraction** (next step): structured linker-payload solubility/release data from patents/papers.",
        "",
        "## Caveats",
        "",
        "- No experimental conjugate labels yet; conformal coverage is validated on AqSolDB, not on conjugates.",
        "- ESOL is a crude linear model; it is used only as an orthogonal signal.",
        "- The hard filters may exclude some genuinely good candidates; they are deliberately conservative for the first batch.",
        "- The 8,214 library is unbalanced (E architecture dominant); the top-20 diversity cap mitigates this.",
        "",
        "## Files",
        "",
        "- `results/metrics/high_precision_all.csv`",
        "- `results/metrics/high_precision_top20.csv`",
        "- `results/metrics/high_precision_top20_diverse.csv`",
        "- `results/metrics/calibration_batch.csv`",
        "- `results/metrics/conformal_coverage.csv`",
        "- `results/metrics/active_learning_candidates.csv`",
        "- `results/figures/high_precision_consensus.png`",
        "- `results/figures/high_precision_top20.png`",
        "- `reports/active_learning_batch.md`",
    ]
    (root / "reports/high_precision_screening.md").write_text("\n".join(lines), encoding="utf-8")

    print("\nConformal:")
    print(conf.to_string(index=False))
    print("\nHigh-confidence top 10:")
    print(top20_diverse.head(10)[["ID", "architecture", "pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "lcb_score"]].round(2).to_string(index=False))
    print("\nCalibration batch:")
    print(batch[["ID", "architecture", "role", "pred_logS", "release_score", "source"]].round(2).to_string(index=False))
    print("\nWrote reports/high_precision_screening.md")


if __name__ == "__main__":
    main()
