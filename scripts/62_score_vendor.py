#!/usr/bin/env python3
"""Score the vendor-sourced pilot library with four models and rank."""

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

# Reuse scoring helpers from script 59.
spec = importlib.util.spec_from_file_location("s59", ROOT / "scripts/59_score_round2.py")
s59 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s59)


def main() -> None:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    df = pd.read_csv(ROOT / "data/processed/vendor_conjugates.csv")
    smiles = df["SMILES"].astype(str).tolist()

    # Chemprop
    cp = pd.read_csv(ROOT / "results/predictions/vendor_chemprop.csv")
    df["chemprop_logS"] = cp["logS"].values
    df["chemprop_var"] = cp["logS_unc"].values

    # XGBoost
    desc_spec = importlib.util.spec_from_file_location("desc", ROOT / "scripts/02_train_descriptor_baseline.py")
    desc = importlib.util.module_from_spec(desc_spec)
    desc_spec.loader.exec_module(desc)
    feats = pd.read_csv(ROOT / "data/processed/descriptor_features.csv")
    tm = feats["split"] == "train"
    med = feats.loc[tm, list(desc.DESCRIPTORS)].median()
    Xtr = feats.loc[tm, list(desc.DESCRIPTORS)].fillna(med).fillna(0).values.astype(np.float64)
    lo = np.nanpercentile(Xtr, 0.1, axis=0); hi = np.nanpercentile(Xtr, 99.9, axis=0)
    xgb = joblib.load(ROOT / "models/descriptor_xgb.joblib")
    F = pd.DataFrame([desc.descriptor_row(s) for s in smiles])
    X = F[list(desc.DESCRIPTORS)].replace([np.inf, -np.inf], np.nan).fillna(med).fillna(0).values.astype(np.float64)
    df["xgb_logS"] = xgb.predict(np.clip(X, lo, hi))

    # CAMV
    camv_model, camv_ckpt = s59.load_camv("models/camv/full_ssl_distill_w02.pt", device)
    mean, logvar = s59.camv_predict(camv_model, camv_ckpt, smiles, device)
    df["camv_logS"] = mean; df["camv_var"] = np.exp(logvar); df["camv_sd"] = np.sqrt(df["camv_var"].clip(lower=0))

    # MOSAIC
    rows = df[["architecture", "msa2_linkage", "sn38_linkage", "lactonization_risk", "SAscore"]].to_dict("records")
    graphs = [s59.build_mosaic_graph(s, r) for s, r in zip(smiles, rows)]
    keep = [i for i, g in enumerate(graphs) if g is not None]
    mos_model, _ = s59.load_mosaic("models/mosaic_seed0.pt", device)
    sol, rel, stab, sa, rel_score = s59.mosaic_predict(mos_model, [graphs[i] for i in keep], device)
    df = df.iloc[keep].reset_index(drop=True)
    df["mosaic_logS"] = sol; df["mosaic_release_score"] = rel_score
    df["mosaic_stability"] = stab; df["mosaic_sa"] = sa

    n = len(df)
    for col in ["chemprop_logS", "xgb_logS", "camv_logS", "mosaic_logS"]:
        df[f"pct_{col}"] = 100.0 * df[col].rank(ascending=False, method="average") / n
    df["mean_pct"] = df[[f"pct_{c}" for c in ["chemprop_logS", "xgb_logS", "camv_logS", "mosaic_logS"]]].mean(axis=1)
    gates = (
        (df.MW <= 1050) & (df.cLogP <= 7.5) & (df.TPSA >= 170)
        & (df.HBD <= 6) & (df.HBA <= 22) & (df.RotBonds <= 30)
        & (df.SAscore <= 5.0) & (df.mosaic_stability >= 0.5)
        & (df.mosaic_release_score >= 0.499)
    )
    out = df[gates].sort_values("mean_pct")
    out.to_csv(ROOT / "results/predictions/vendor_ranked.csv", index=False)

    lines = [
        "# Vendor building-block pilot（供应商 building-block 试点库）",
        "",
        "Source: Enamine-source compounds retrieved from PubChem (vendor catalog proxy;",
        "stock status not independently verified). Linkers are single hydroxypiperidine/piperazine",
        "amino alcohols; MSA-2 amide + SN38 carbonate.",
        "",
        f"Vendor linkers after reactive-group filter: 125; conjugates: **{n}**; after developability gates: **{len(out)}**.",
        "",
        "| rank | ID | vendor CID | linker | MW | cLogP | RotBonds | SAscore | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% |",
        "|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for i, (_, r) in enumerate(out.head(20).iterrows(), 1):
        lines.append(
            f"| {i} | {r['ID']} | {r['vendor_CID']} | {r['linker']} | {r['MW']:.0f} | "
            f"{r['cLogP']:.2f} | {int(r['RotBonds'])} | {r['SAscore']:.2f} | "
            f"{r['pct_chemprop_logS']:.1f} | {r['pct_xgb_logS']:.1f} | "
            f"{r['pct_camv_logS']:.1f} | {r['pct_mosaic_logS']:.1f} | **{r['mean_pct']:.1f}** |"
        )
    lines += [
        "",
        "## Caveats",
        "",
        "- This is a **pilot**: PubChem's Enamine source is a proxy; the official Enamine SDF",
        "  (≈223k rush-delivery building blocks) requires free registration and could not be downloaded here.",
        "- Only 125 clean amino-alcohol linkers survived reactive-group filtering; a full vendor",
        "  integration needs the official catalog.",
        "- No experimental data; ranking is model-based only.",
        "",
    ]
    (ROOT / "reports/VENDOR_LIBRARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"vendor ranked: {len(out)} / {n}; wrote reports/VENDOR_LIBRARY.md", flush=True)


if __name__ == "__main__":
    main()
