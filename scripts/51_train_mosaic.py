#!/usr/bin/env python3
"""Train MOSAIC-Net: multi-objective conjugate predictor.

Tasks and label sources
-----------------------
- solubility : AqSolDB experimental logS (real labels)
- release    : rule-informed weak labels from linker chemistry
               (ester -> fast, carbonate -> medium, carbamate -> slow)
- stability  : lactonization/lability risk from MSA-2 ester (weak label)
- synthesis  : RDKit SAscore (computed)

The release/stability labels are chemistry priors, not experimental kinetics;
the model distills them. Evaluation on real literature structures is separate.

Run
---
python scripts/51_train_mosaic.py --virtual-n 10000 --epochs 40
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from sklearn.metrics import mean_absolute_error, r2_score
from scipy.stats import spearmanr
from torch.utils.data import DataLoader, Dataset

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from mosaic_core import MosaicGraph, build_mosaic_graph, collate_mosaic  # noqa: E402


def release_class(arch: str) -> float:
    """Rule-informed 0=slow, 1=medium, 2=fast."""
    return {
        "A_amide_carbonate": 1.0,
        "B_ester_carbonate": 2.0,
        "C_amide_ester": 2.0,
        "D_ester_ester": 2.0,
        "E_amide_carbamate": 0.0,
        "F_ester_carbamate": 2.0,
    }.get(str(arch), float("nan"))


def stability_label(lact) -> float:
    """1 = no lactonization risk (more stable), 0 = risk."""
    if lact is True or str(lact).lower() == "true":
        return 0.0
    if lact is False or str(lact).lower() == "false":
        return 1.0
    return float("nan")


class MosaicDataset(Dataset):
    def __init__(self, items: list[MosaicGraph]):
        self.items = items

    def __len__(self):
        return len(self.items)

    def __getitem__(self, idx):
        return self.items[idx]


def aq_items(split: str) -> list[MosaicGraph]:
    df = pd.read_csv(ROOT / f"data/processed/{split}.csv")
    df = df[df["SMILES"].notna()]
    out = []
    for _, r in df.iterrows():
        g = build_mosaic_graph(r["SMILES"], {"logS": r["logS"]})
        if g is not None:
            out.append(g)
    return out


def virtual_items(n: int, seed: int, exclude: set | None = None) -> list[MosaicGraph]:
    df = pd.read_csv(ROOT / "data/processed/merged_large_conjugates.csv")
    if exclude:
        df = df.drop(index=[i for i in exclude if i in df.index])
    if n and n < len(df):
        df = df.sample(n=n, random_state=seed)
    out = []
    for _, r in df.iterrows():
        row = {
            "architecture": r["architecture"],
            "msa2_linkage": r["msa2_linkage"],
            "sn38_linkage": r["sn38_linkage"],
            "lactonization_risk": r["lactonization_risk"],
            "SAscore": r["SAscore"],
            "release_class": release_class(r["architecture"]),
            "stability_label": stability_label(r["lactonization_risk"]),
        }
        g = build_mosaic_graph(r["SMILES"], row)
        if g is not None:
            out.append(g)
    return out


def to_device(batch, device):
    return {k: v.to(device) if torch.is_tensor(v) else v for k, v in batch.items()}


def zero_chem(items: list[MosaicGraph]) -> None:
    """Ablation: hide the explicit chemistry prior; keep structure only."""
    for g in items:
        g.chem = np.zeros_like(g.chem)


def masked_metrics(pred, y, kind="reg"):
    mask = torch.isfinite(y)
    if not mask.any():
        return None
    p = pred[mask]
    t = y[mask]
    if kind == "reg":
        return float(torch.sqrt(torch.mean((p - t) ** 2)))
    if kind == "bin":
        return float(((torch.sigmoid(p) > 0.5).float() == t).float().mean())
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--virtual-n", type=int, default=10000)
    ap.add_argument("--epochs", type=int, default=40)
    ap.add_argument("--patience", type=int, default=10)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--hidden", type=int, default=128)
    ap.add_argument("--layers", type=int, default=3)
    ap.add_argument("--n-transformer", type=int, default=1)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--drop-chem", action="store_true",
                    help="ablation: zero the chemistry-prior vector (structure only)")
    ap.add_argument("--out", default="models/mosaic_seed0.pt")
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    t0 = time.time()
    tr_aq = aq_items("train")
    va_aq = aq_items("valid")
    te_aq = aq_items("test")
    print(f"AqSolDB items: {len(tr_aq)}/{len(va_aq)}/{len(te_aq)} in {time.time()-t0:.0f}s", flush=True)
    vir = virtual_items(args.virtual_n, args.seed)
    if args.drop_chem:
        for group in (tr_aq, va_aq, te_aq, vir):
            zero_chem(group)
        print("ablation: chemistry prior zeroed (structure only)", flush=True)
    n_val = min(1000, max(100, int(0.1 * len(vir))))
    vir_tr, vir_va = vir[:-n_val], vir[-n_val:]
    print(f"Virtual items: train {len(vir_tr)} val {len(vir_va)}", flush=True)

    train_items = tr_aq + vir_tr
    print(f"Total train items: {len(train_items)}", flush=True)
    train_loader = DataLoader(
        MosaicDataset(train_items), batch_size=args.batch_size, shuffle=True,
        num_workers=args.workers, collate_fn=collate_mosaic, pin_memory=True,
        persistent_workers=args.workers > 0,
    )
    va_aq_loader = DataLoader(
        MosaicDataset(va_aq), batch_size=args.batch_size, shuffle=False,
        num_workers=args.workers, collate_fn=collate_mosaic, pin_memory=True,
    )
    vir_va_loader = DataLoader(
        MosaicDataset(vir_va), batch_size=args.batch_size, shuffle=False,
        num_workers=args.workers, collate_fn=collate_mosaic, pin_memory=True,
    )
    te_aq_loader = DataLoader(
        MosaicDataset(te_aq), batch_size=args.batch_size, shuffle=False,
        num_workers=args.workers, collate_fn=collate_mosaic, pin_memory=True,
    )

    from mosaic_core import MosaicNet

    model = MosaicNet(
        hidden=args.hidden, layers=args.layers, n_heads=4,
        n_transformer=args.n_transformer,
    ).to(device)
    print(f"MOSAIC params: {sum(p.numel() for p in model.parameters())/1e6:.2f}M", flush=True)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(
        opt, mode="min", factor=0.5, patience=5, min_lr=1e-5
    )

    best_score, best_state, best_epoch, bad = float("inf"), None, -1, 0
    history = []
    for epoch in range(1, args.epochs + 1):
        model.train()
        t_epoch = time.time()
        total, n = 0.0, 0
        for batch in train_loader:
            batch = to_device(batch, device)
            out = model(batch)

            loss = torch.tensor(0.0, device=device)
            # solubility NLL
            m = torch.isfinite(batch["y_logS"])
            if m.any():
                y = batch["y_logS"][m]
                mean = out["sol_mean"][m]
                logvar = out["sol_logvar"][m]
                loss = loss + 0.5 * (logvar + (y - mean) ** 2 / logvar.exp()).mean()
            # release CE
            m = torch.isfinite(batch["y_release"])
            if m.any():
                loss = loss + 0.5 * F.cross_entropy(
                    out["release_logits"][m], batch["y_release"][m].long()
                )
            # stability BCE
            m = torch.isfinite(batch["y_stability"])
            if m.any():
                loss = loss + 0.5 * F.binary_cross_entropy_with_logits(
                    out["stability_logit"][m], batch["y_stability"][m]
                )
            # synthesis MSE (SAscore / 10)
            m = torch.isfinite(batch["y_sa"])
            if m.any():
                loss = loss + 0.1 * F.mse_loss(
                    out["sa_pred"][m], batch["y_sa"][m] / 10.0
                )
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            opt.step()
            total += loss.item() * batch["n_mols"]
            n += batch["n_mols"]

        # validation
        model.eval()
        with torch.no_grad():
            sol_rmse = []
            for batch in va_aq_loader:
                batch = to_device(batch, device)
                out = model(batch)
                m = torch.isfinite(batch["y_logS"])
                if m.any():
                    sol_rmse.append((out["sol_mean"][m] - batch["y_logS"][m]) ** 2)
            sol_rmse = torch.sqrt(torch.cat(sol_rmse).mean()).item() if sol_rmse else 9.9
            rel_acc, stab_acc, sa_rmse = [], [], []
            for batch in vir_va_loader:
                batch = to_device(batch, device)
                out = model(batch)
                m = torch.isfinite(batch["y_release"])
                if m.any():
                    rel_acc.append(((out["release_logits"][m].argmax(-1) == batch["y_release"][m].long()).float()).mean())
                m = torch.isfinite(batch["y_stability"])
                if m.any():
                    stab_acc.append(((torch.sigmoid(out["stability_logit"][m]) > 0.5).float() == batch["y_stability"][m]).float().mean())
                m = torch.isfinite(batch["y_sa"])
                if m.any():
                    sa_rmse.append(((out["sa_pred"][m] - batch["y_sa"][m] / 10.0) ** 2).mean())
            rel_acc = float(torch.stack(rel_acc).mean()) if rel_acc else 0.0
            stab_acc = float(torch.stack(stab_acc).mean()) if stab_acc else 0.0
            sa_rmse = float(torch.sqrt(torch.stack(sa_rmse).mean())) if sa_rmse else 9.9
        score = sol_rmse + 0.3 * (1 - rel_acc) + 0.3 * (1 - stab_acc) + 0.2 * sa_rmse
        sched.step(score)
        history.append({
            "epoch": epoch, "train_loss": total / max(n, 1),
            "sol_rmse": sol_rmse, "release_acc": rel_acc,
            "stability_acc": stab_acc, "sa_rmse": sa_rmse, "score": score,
        })
        print(
            f"epoch {epoch:3d} loss {total/max(n,1):.4f} sol RMSE {sol_rmse:.4f} "
            f"release acc {rel_acc:.3f} stability acc {stab_acc:.3f} "
            f"SA RMSE {sa_rmse:.3f} ({time.time()-t_epoch:.1f}s)",
            flush=True,
        )
        if score < best_score - 1e-4:
            best_score, best_epoch, bad = score, epoch, 0
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= args.patience:
                print(f"early stop at epoch {epoch} (best {best_epoch})", flush=True)
                break

    if best_state is not None:
        model.load_state_dict(best_state)
    out_path = ROOT / args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    torch.save({
        "model": model.state_dict(),
        "config": {"hidden": args.hidden, "layers": args.layers,
                   "n_transformer": args.n_transformer, "seed": args.seed,
                   "drop_chem": bool(args.drop_chem)},
        "best_epoch": best_epoch,
        "history": history,
    }, out_path)
    (ROOT / f"results/metrics/{out_path.stem}_history.json").write_text(
        json.dumps(history, indent=2), encoding="utf-8"
    )
    print(f"saved {out_path}; best epoch {best_epoch}", flush=True)


if __name__ == "__main__":
    main()
