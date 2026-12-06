#!/usr/bin/env python3
"""Score the focused branched library with XGBoost, CAMV and MOSAIC; rank."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

spec = importlib.util.spec_from_file_location("s59", ROOT / "scripts/59_score_round2.py")
s59 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s59)


def main() -> None:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    df = pd.read_csv(ROOT / "data/processed/focused_branched_filtered_v2.csv")
    smiles = df["SMILES"].astype(str).tolist()
    print("library", len(df), flush=True)

    cp = pd.read_csv(ROOT / "results/predictions/focused_branched_chemprop_v2.csv")
    df["chemprop_logS"] = cp["logS"].values
    df["chemprop_var"] = cp["logS_unc"].values

    desc_spec = importlib.util.spec_from_file_location("desc", ROOT / "scripts/02_train_descriptor_baseline.py")
    desc = importlib.util.module_from_spec(desc_spec)
    desc_spec.loader.exec_module(desc)
    feats = pd.read_csv(ROOT / "data/processed/descriptor_features.csv")
    tm = feats["split"] == "train"
    cols = list(desc.DESCRIPTORS)
    med = feats.loc[tm, cols].median()
    Xtr = feats.loc[tm, cols].fillna(med).fillna(0).values.astype(np.float64)
    lo = np.nanpercentile(Xtr, 0.1, axis=0); hi = np.nanpercentile(Xtr, 99.9, axis=0)
    xgb = joblib.load(ROOT / "models/descriptor_xgb.joblib")
    F = pd.DataFrame([desc.descriptor_row(s) for s in smiles])
    X = F[cols].replace([np.inf, -np.inf], np.nan).fillna(med).fillna(0).values.astype(np.float64)
    df["xgb_logS"] = xgb.predict(np.clip(X, lo, hi))
    print("xgb done", flush=True)

    camv_model, camv_ckpt = s59.load_camv("models/camv/full_ssl_distill_w02.pt", device)
    mean, logvar = s59.camv_predict(camv_model, camv_ckpt, smiles, device)
    df["camv_logS"] = mean; df["camv_var"] = np.exp(logvar); df["camv_sd"] = np.sqrt(df["camv_var"].clip(lower=0))
    print("camv done", flush=True)

    rows = [{
        "architecture": "B_ester_carbonate",
        "msa2_linkage": "ester",
        "sn38_linkage": "carbonate",
        "lactonization_risk": True,
        "SAscore": float(r["SA"]),
    } for _, r in df.iterrows()]
    graphs = [s59.build_mosaic_graph(s, r) for s, r in zip(smiles, rows)]
    keep = [i for i, g in enumerate(graphs) if g is not None]
    mos_model, _ = s59.load_mosaic("models/mosaic_seed0.pt", device)
    sol, rel, stab, sa, rel_score = s59.mosaic_predict(mos_model, [graphs[i] for i in keep], device)
    df = df.iloc[keep].reset_index(drop=True)
    df["mosaic_logS"] = sol; df["mosaic_release_score"] = rel_score
    df["mosaic_stability"] = stab; df["mosaic_sa"] = sa
    print("mosaic done", flush=True)

    n = len(df)
    for c in ["chemprop_logS", "xgb_logS", "camv_logS", "mosaic_logS"]:
        df[f"pct_{c}"] = 100.0 * df[c].rank(ascending=False, method="average") / n
    df["mean_pct"] = df[[f"pct_{c}" for c in ["chemprop_logS", "xgb_logS", "camv_logS", "mosaic_logS"]]].mean(axis=1)
    df["n_top1"] = sum((df[f"pct_{c}"] <= 1.0).astype(int) for c in ["chemprop_logS", "xgb_logS", "camv_logS", "mosaic_logS"])
    df["n_top5"] = sum((df[f"pct_{c}"] <= 5.0).astype(int) for c in ["chemprop_logS", "xgb_logS", "camv_logS", "mosaic_logS"])
    df = df.sort_values("mean_pct").reset_index(drop=True)
    df.to_csv(ROOT / "results/predictions/focused_branched_ranked_v2.csv", index=False)

    top = df.head(30)
    lines = [
        "# Focused branched library ranking",
        "",
        f"Library: {n:,} after the injectable branched-prodrug window "
        "(MW ≤1400, cLogP ≤7.5, TPSA ≥170, HBD ≤6, HBA ≤26, RotBonds ≤40, SA ≤6.0).",
        "",
        f"**Primary convergence (top 1% under ≥3 of 4): {int((df.n_top1 >= 3).sum())} candidates.**",
        f"Secondary (top 5% under ≥3 of 4): {int((df.n_top5 >= 3).sum())} candidates.",
        "",
        "Primary model convergence: top 1% under ≥3 of Chemprop / XGBoost / CAMV / MOSAIC.",
        "",
        "| rank | ID | MSA-2 linkage | CPT CID | branch | PEG acid | MW | RotBonds | SA | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% | n_top1 |",
        "|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for i, (_, r) in enumerate(top.iterrows(), 1):
        lines.append(
            f"| {i} | {r['ID']} | {r['msa2_linkage']} | {r['cpt_cid']} | {r['branch']} | "
            f"{r['peg_acid']} | {r['MW']:.0f} | {int(r['RotBonds'])} | {r['SA']:.2f} | "
            f"{r['pct_chemprop_logS']:.2f} | {r['pct_xgb_logS']:.2f} | "
            f"{r['pct_camv_logS']:.2f} | {r['pct_mosaic_logS']:.2f} | "
            f"**{r['mean_pct']:.2f}** | {int(r['n_top1'])} |"
        )
    lines += ["", "## Caveats", "",
              "- MSA-2 is attached by a **cleavable ester**; release to free MSA-2 must be measured.",
              "- All candidates are virtual; no STING or cytotoxicity data.",
              "- The window is for injectable prodrugs, not oral bioavailability.", ""]
    (ROOT / "reports/FOCUSED_BRANCHED_RANKING_V2.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote reports/FOCUSED_BRANCHED_RANKING_V2.md", flush=True)


if __name__ == "__main__":
    main()
