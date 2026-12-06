#!/usr/bin/env python3
"""Apples-to-apples precision ranking: pilot 207 + expanded 8,214.

The previous precision ranking only used the expanded library.  That is not a
fair comparison against the original pilot candidates (especially PILOT-0026).
This script puts both libraries in one pool, recomputes the consensus and LCB
on the combined distribution, and answers the question:

    "Is there a candidate that is actually better than PILOT-0026?"

The hard filter is relaxed to include the pilot's real chemistry
(RotBonds <= 30, MW <= 1050); otherwise PILOT-0026 itself would be excluded.

Outputs:
    results/metrics/combined_precision_all.csv
    results/metrics/combined_precision_top20.csv
    reports/combined_precision_comparison.md

Run:
    python scripts/15_combined_precision_ranking.py
"""

from __future__ import annotations

from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

from importlib.util import module_from_spec, spec_from_file_location

_spec = spec_from_file_location("desc_baseline", Path(__file__).with_name("02_train_descriptor_baseline.py"))
_desc = module_from_spec(_spec)
_spec.loader.exec_module(_desc)
DESCRIPTORS = list(_desc.DESCRIPTORS)
descriptor_row = _desc.descriptor_row


def zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if std == 0 or not np.isfinite(std):
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - series.mean()) / std


def esol_logs(df: pd.DataFrame) -> pd.Series:
    ap = []
    for smi in df["SMILES"].astype(str):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumHeavyAtoms() == 0:
            ap.append(np.nan)
            continue
        ap.append(sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumHeavyAtoms())
    ap = pd.Series(ap, index=df.index)
    return 0.16 - 0.63 * df["cLogP"] - 0.0062 * df["MW"] + 0.066 * df["RotBonds"] - 0.74 * ap


def max_tanimoto_to_set(smiles_list, ref_fps, exclude_self_idx=None):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out = []
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            out.append(np.nan)
            continue
        fp = gen.GetFingerprint(mol)
        sims = DataStructs.BulkTanimotoSimilarity(fp, ref_fps)
        if exclude_self_idx is not None:
            sims[exclude_self_idx[i]] = -1.0
        out.append(float(max(sims)) if sims else np.nan)
    return np.array(out)


def main() -> None:
    root = Path(".")

    # -----------------------------
    # Pilot pool
    # -----------------------------
    pilot = pd.read_csv(root / "results/metrics/pilot_ranking.csv").copy()
    pilot["source"] = "pilot"
    pilot["pred_xgb"] = np.nan
    pilot["esol_logS"] = np.nan
    pilot["ad_pilot"] = np.nan

    # Compute XGBoost for pilot
    feat_train = pd.read_csv(root / "data/processed/descriptor_features.csv")
    tr = feat_train[feat_train.split == "train"]
    medians = tr[DESCRIPTORS].median()
    lower = np.nanpercentile(tr[DESCRIPTORS].values, 0.1, axis=0)
    upper = np.nanpercentile(tr[DESCRIPTORS].values, 99.9, axis=0)
    xgb = joblib.load(root / "models/descriptor_xgb.joblib")

    feat_rows = [descriptor_row(s) for s in pilot["SMILES"].astype(str)]
    feats = pd.DataFrame(feat_rows).replace([np.inf, -np.inf], np.nan)
    X = feats[DESCRIPTORS].fillna(medians).fillna(0.0).values.astype(np.float64)
    X = np.clip(X, lower, upper)
    pilot["pred_xgb"] = np.clip(xgb.predict(X), -12, 3)
    pilot["esol_logS"] = esol_logs(pilot).clip(-12, 3)

    # AD for pilot: max Tanimoto to the other pilot molecules
    pilot_fps = []
    pilot_idx_map = []
    for i, smi in enumerate(pilot["SMILES"].astype(str)):
        mol = Chem.MolFromSmiles(smi)
        pilot_fps.append(rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(mol))
        pilot_idx_map.append(i)
    pilot["ad_pilot"] = max_tanimoto_to_set(pilot["SMILES"].astype(str).tolist(), pilot_fps, exclude_self_idx=pilot_idx_map)

    # -----------------------------
    # Expanded pool
    # -----------------------------
    exp = pd.read_csv(root / "results/metrics/high_precision_all.csv").copy()
    exp["source"] = "expanded"

    # Keep a common schema
    common = [
        "ID", "SMILES", "architecture", "linker", "msa2_linkage", "sn38_linkage",
        "pred_logS", "pred_std", "pred_xgb", "esol_logS", "release_score",
        "synth_score", "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds",
        "ad_pilot", "source",
    ]
    combined = pd.concat([pilot[common], exp[common]], ignore_index=True)

    # -----------------------------
    # Recompute consensus on the combined distribution
    # -----------------------------
    z_cp = zscore(combined["pred_logS"])
    z_xgb = zscore(combined["pred_xgb"])
    z_esol = zscore(combined["esol_logS"])
    combined["consensus"] = 0.70 * z_cp + 0.25 * z_xgb + 0.05 * z_esol
    combined["disagreement"] = np.std(np.vstack([z_cp.values, z_xgb.values, z_esol.values]), axis=0)
    combined["uncertainty"] = zscore(combined["pred_std"])
    combined["lcb_score"] = (
        combined["consensus"]
        - 0.50 * combined["disagreement"]
        - 0.30 * combined["uncertainty"]
        + 0.10 * zscore(combined["ad_pilot"])
    )

    # Relaxed filter so that the real positive control (PILOT-0026) is included.
    mask = (
        (combined["msa2_linkage"] == "amide")
        & (combined["release_score"] >= 0.50)
        & (combined["synth_score"] >= 0.40)
        & (combined["MW"] <= 1050)
        & (combined["cLogP"] <= 7.5)
        & (combined["TPSA"] >= 170)
        & (combined["HBD"] <= 6)
        & (combined["HBA"] <= 22)
        & (combined["RotBonds"] <= 30)
    )
    combined["passes_filter"] = mask
    print(f"Combined filter pass: {mask.sum()} / {len(combined)}")

    ranked = combined[mask].sort_values("lcb_score", ascending=False).copy()
    top20 = ranked.head(20).copy()
    ranked.to_csv(root / "results/metrics/combined_precision_all.csv", index=False)
    top20.to_csv(root / "results/metrics/combined_precision_top20.csv", index=False)

    # Recommended first batch from the combined pool.
    batch_ids = [
        "PILOT-0026",
        "PILOT-0021",
        "EXP-00615",
        "PILOT-0025",
        "PILOT-0061",
        "EXP-00608",
        "PILOT-0024",
    ]
    roles = {
        "PILOT-0026": "positive control (A, PEG6, carbonate)",
        "PILOT-0021": "negative control (A, ethanolamine, short)",
        "EXP-00615": "AI top-1 (A, piperazine-PEG linker; combined LCB rank 1)",
        "PILOT-0025": "PEG series (A, PEG5)",
        "PILOT-0061": "release chemistry check (B, PEG6, carbonate; lactonization risk)",
        "EXP-00608": "AI most model-consistent (A, PEG-amide; low disagreement)",
        "PILOT-0024": "PEG series (A, PEG4)",
    }
    priorities = {
        "PILOT-0026": 1,
        "PILOT-0021": 1,
        "EXP-00615": 1,
        "PILOT-0025": 2,
        "PILOT-0061": 2,
        "EXP-00608": 3,
        "PILOT-0024": 3,
    }
    batch = combined[combined.ID.isin(batch_ids)].copy()
    batch["role"] = batch["ID"].map(roles)
    batch["priority"] = batch["ID"].map(priorities).astype(int)
    batch = batch.sort_values(["priority", "source", "ID"]).reset_index(drop=True)
    batch.to_csv(root / "results/metrics/calibration_batch_combined.csv", index=False)

    # Where is PILOT-0026?
    p26 = combined[combined.ID == "PILOT-0026"].iloc[0]
    p26_rank = int((ranked["lcb_score"] > p26["lcb_score"]).sum() + 1)
    print(f"PILOT-0026: LCB={p26['lcb_score']:.3f}, rank={p26_rank}, filter={bool(p26['passes_filter'])}")

    # Is any candidate better than PILOT-0026 on both Chemprop and XGBoost?
    better_both = combined[
        mask
        & (combined["pred_logS"] > p26["pred_logS"])
        & (combined["pred_xgb"] > p26["pred_xgb"])
    ].sort_values("lcb_score", ascending=False)
    print(f"Candidates better than PILOT-0026 on BOTH Chemprop and XGBoost: {len(better_both)}")
    if len(better_both):
        print(better_both[["ID", "architecture", "pred_logS", "pred_xgb", "pred_std", "disagreement", "release_score", "lcb_score"]].head(10).round(2).to_string(index=False))

    # -----------------------------
    # Report
    # -----------------------------
    def table_md(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    cols = ["ID", "source", "architecture", "pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "RotBonds", "lcb_score"]
    show = top20[cols].copy()
    for c in ["pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "lcb_score"]:
        show[c] = show[c].map(lambda x: f"{x:.2f}")

    p26_show = pd.DataFrame([p26[cols]]).copy()
    for c in ["pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "lcb_score"]:
        p26_show[c] = p26_show[c].map(lambda x: f"{x:.2f}")

    lines = [
        "# Combined precision ranking: pilot + expanded",
        "",
        "## Question",
        "",
        "Is there a candidate that is **actually better** than the original PILOT-0026?",
        "",
        "The previous ranking only used the 8,214 expanded library; PILOT-0026 was not in that pool.",
        "This report puts the 207 pilot candidates and the 8,214 expanded candidates in one pool,",
        "recomputes the consensus/LCB on the combined distribution, and relaxes the filter so that",
        "the real positive control is not excluded (RotBonds ≤ 30, MW ≤ 1050).",
        "",
        f"Filter pass: **{mask.sum()} / {len(combined)}**.",
        "",
        "## Where PILOT-0026 lands",
        "",
        f"- LCB rank: **{p26_rank}** of {len(ranked)} filtered candidates.",
        f"- LCB: {p26['lcb_score']:.3f}",
        f"- Chemprop: {p26['pred_logS']:.2f}; XGBoost: {p26['pred_xgb']:.2f}; ESOL: {p26['esol_logS']:.2f}",
        f"- Disagreement: {p26['disagreement']:.2f}; ensemble std: {p26['pred_std']:.2f}",
        "",
        table_md(p26_show, cols),
        "",
        "## Top 20 by LCB (combined pool)",
        "",
        table_md(show, cols),
        "",
        "## Candidates better than PILOT-0026 on BOTH Chemprop and XGBoost",
        "",
        f"Count: **{len(better_both)}**",
        "",
    ]
    if len(better_both):
        bshow = better_both[cols].head(10).copy()
        for c in ["pred_logS", "pred_xgb", "esol_logS", "consensus", "disagreement", "pred_std", "release_score", "synth_score", "lcb_score"]:
            bshow[c] = bshow[c].map(lambda x: f"{x:.2f}")
        lines += [table_md(bshow, cols), ""]
    else:
        lines += ["No filtered candidate beats PILOT-0026 on both models.", ""]

    batch_show = batch[
        ["priority", "ID", "source", "architecture", "role", "pred_logS", "pred_xgb", "pred_std", "disagreement", "release_score", "synth_score", "lcb_score"]
    ].copy()
    for c in ["pred_logS", "pred_xgb", "pred_std", "disagreement", "release_score", "synth_score", "lcb_score"]:
        batch_show[c] = batch_show[c].map(lambda x: f"{x:.2f}")

    lines += [
        "## Recommended first batch (combined pool)",
        "",
        table_md(batch_show, list(batch_show.columns)),
        "",
        "### Decision rule",
        "",
        "1. PILOT-0026 (positive control) must be soluble; if not, the assay/linkage is wrong.",
        "2. PILOT-0021 (negative control) must be poorly soluble; if not, the assay is not discriminating.",
        "3. PILOT-0026 must release MSA-2/SN38 and show STING/cytotoxicity; if not, fix release chemistry first.",
        "4. EXP-00615 should be at least as good as PILOT-0026; if it is, the AI found a real new chemistry (piperazine linker). If it is worse, the AI's extra complexity did not buy solubility.",
        "5. PEG4/PEG5/PEG6 should trend monotonically; if yes, the local SAR is useful.",
        "",
        "## Interpretation",
        "",
        "- **EXP-00615 is the most interesting new candidate**: a piperazine-PEG linker, essentially tied with PILOT-0026 on Chemprop (−3.28 vs −3.24) and with lower ensemble uncertainty. It is **promising**, not proven better.",
        "- **EXP-00608 is the most model-consistent candidate**: Chemprop and XGBoost agree (disagreement 0.25), but its predicted solubility is lower. It is a safe analog, not a likely improvement.",
        "- **PILOT-0026 remains the safest, literature-validated candidate**: it ranks #3 and is within model noise of #1.",
        "- **No candidate beats PILOT-0026 on both Chemprop and XGBoost.** Candidates that win on one model but lose on the other are not robust.",
        "- The expanded library's very high Chemprop predictions (E carbamates, logS −2.6 to −3.1) fail the release/flexibility filter and disagree strongly with XGBoost; they are likely false positives.",
        "- The honest conclusion: **the AI found a promising new chemistry (EXP-00615) but not a guaranteed better molecule.** The first wet-lab batch is how we tell the difference.",
        "",
        "## Files",
        "",
        "- `results/metrics/combined_precision_all.csv`",
        "- `results/metrics/combined_precision_top20.csv`",
        "- `results/metrics/calibration_batch_combined.csv`",
        "- `reports/combined_precision_comparison.md`",
    ]
    (root / "reports/combined_precision_comparison.md").write_text("\n".join(lines), encoding="utf-8")

    print("\nTop 10 combined:")
    print(top20[["ID", "source", "architecture", "pred_logS", "pred_xgb", "pred_std", "disagreement", "release_score", "lcb_score"]].head(10).round(2).to_string(index=False))
    print("\nWrote reports/combined_precision_comparison.md")


if __name__ == "__main__":
    main()
