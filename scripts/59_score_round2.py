#!/usr/bin/env python3
"""Score the A-architecture subset of the 94k pool with CAMV and MOSAIC.

Pre-registration: reports/ROUND2_SEARCH_PREREG.md
Outputs: results/predictions/round2_camv_mosaic.csv
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from camv_core import CAMVNet, CAMVDataset, collate_graphs  # noqa: E402
from mosaic_core import (  # noqa: E402
    MosaicGraph, MosaicNet, build_mosaic_graph, collate_mosaic,
)


def load_camv(path: str, device):
    ckpt = torch.load(ROOT / path, map_location="cpu", weights_only=False)
    cfg = ckpt["config"]
    model = CAMVNet(
        hidden=cfg["hidden"], layers=cfg["layers"], dropout=0.0,
        use_frag=cfg["use_frag"], use_desc=cfg["use_desc"],
        use_fp=cfg.get("use_fp", False),
    ).to(device)
    model.load_state_dict(ckpt["model"])
    model.eval()
    return model, ckpt


@torch.no_grad()
def camv_predict(model, ckpt, smiles, device, batch_size=64, workers=4):
    ds = CAMVDataset(smiles, np.full(len(smiles), np.nan), np.full(len(smiles), np.nan))
    loader = DataLoader(
        ds, batch_size=batch_size, shuffle=False, num_workers=workers,
        collate_fn=collate_graphs, pin_memory=True,
    )
    means, logvars = [], []
    for batch in loader:
        batch = {k: v.to(device) if torch.is_tensor(v) else v for k, v in batch.items()}
        out = model(batch)
        means.append(out["mean"].cpu().numpy())
        logvars.append(out["logvar"].cpu().numpy())
    mean = np.concatenate(means) * ckpt["y_std"] + ckpt["y_mean"]
    return mean, np.concatenate(logvars)


def load_mosaic(path: str, device):
    ckpt = torch.load(ROOT / path, map_location="cpu", weights_only=False)
    cfg = ckpt["config"]
    model = MosaicNet(
        hidden=cfg["hidden"], layers=cfg["layers"],
        n_heads=4, n_transformer=cfg["n_transformer"], dropout=0.0,
    ).to(device)
    model.load_state_dict(ckpt["model"])
    model.eval()
    return model, ckpt


@torch.no_grad()
def mosaic_predict(model, graphs, device, batch_size=64, workers=4):
    loader = DataLoader(
        graphs, batch_size=batch_size, shuffle=False, num_workers=workers,
        collate_fn=collate_mosaic, pin_memory=True,
    )
    sol, rel, stab, sa = [], [], [], []
    for batch in loader:
        batch = {k: v.to(device) if torch.is_tensor(v) else v for k, v in batch.items()}
        out = model(batch)
        sol.append(out["sol_mean"].cpu().numpy())
        rel.append(torch.softmax(out["release_logits"], -1).cpu().numpy())
        stab.append(torch.sigmoid(out["stability_logit"]).cpu().numpy())
        sa.append(out["sa_pred"].cpu().numpy() * 10.0)
    rel = np.concatenate(rel)
    return (
        np.concatenate(sol), rel, np.concatenate(stab), np.concatenate(sa),
        (rel[:, 1] + 2.0 * rel[:, 2]) / 2.0,
    )


def main() -> None:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    df = pd.read_csv(ROOT / "data/processed/large_conjugates.csv")
    df = df[df["architecture"] == "A_amide_carbonate"].reset_index(drop=True)
    print(f"A candidates: {len(df)}", flush=True)

    # CAMV
    camv_model, camv_ckpt = load_camv("models/camv/full_ssl_distill_w02.pt", device)
    smiles = df["SMILES"].astype(str).tolist()
    mean, logvar = camv_predict(camv_model, camv_ckpt, smiles, device)
    df["camv_logS"] = mean
    df["camv_var"] = np.exp(logvar)
    df["camv_sd"] = np.sqrt(df["camv_var"].clip(lower=0))
    print("CAMV done", flush=True)

    # MOSAIC
    rows = df[["architecture", "msa2_linkage", "sn38_linkage",
               "lactonization_risk", "SAscore"]].to_dict("records")
    graphs = []
    for smi, row in zip(smiles, rows):
        g = build_mosaic_graph(smi, row)
        graphs.append(g)
    keep = [i for i, g in enumerate(graphs) if g is not None]
    print(f"MOSAIC graphs: {len(keep)}/{len(graphs)}", flush=True)
    mos_model, _ = load_mosaic("models/mosaic_seed0.pt", device)
    sol, rel, stab, sa, rel_score = mosaic_predict(
        mos_model, [graphs[i] for i in keep], device
    )
    df = df.iloc[keep].reset_index(drop=True)
    df["mosaic_logS"] = sol
    df["mosaic_release_fast"] = rel[:, 2]
    df["mosaic_release_score"] = rel_score
    df["mosaic_stability"] = stab
    df["mosaic_sa"] = sa
    print("MOSAIC done", flush=True)

    cols = ["ID", "SMILES", "architecture", "linker", "msa2_linkage", "sn38_linkage",
            "lactonization_risk", "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds",
            "SAscore", "synth_score", "camv_logS", "camv_var", "camv_sd",
            "mosaic_logS", "mosaic_release_fast", "mosaic_release_score",
            "mosaic_stability", "mosaic_sa"]
    df[cols].to_csv(ROOT / "results/predictions/round2_camv_mosaic.csv", index=False)
    print("wrote results/predictions/round2_camv_mosaic.csv", flush=True)


if __name__ == "__main__":
    main()
