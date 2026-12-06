#!/usr/bin/env python3
"""Fine-tune CAMV-Net on AqSolDB with optional virtual-library SSL initialization.

Examples
--------
# Ablation: whole-graph only
python scripts/41_train_camv.py --variant whole --seed 0

# Ablation: whole graph + descriptors
python scripts/41_train_camv.py --variant whole_desc --seed 0

# Full model, scratch
python scripts/41_train_camv.py --variant full --seed 0

# Full model, initialized from virtual masked-atom pretraining
python scripts/41_train_camv.py --variant full --pretrained models/camv/pretrained_encoder.pt --seed 0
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
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from camv_core import CAMVDataset, CAMVNet, collate_graphs  # noqa: E402


def set_seed(seed: int) -> None:
    torch.manual_seed(seed)
    np.random.seed(seed)
    torch.cuda.manual_seed_all(seed)


def to_device(batch: dict, device: torch.device) -> dict:
    out = {}
    for k, v in batch.items():
        out[k] = v.to(device, non_blocking=True) if torch.is_tensor(v) else v
    return out


def regression_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    return {
        "rmse": float(np.sqrt(np.mean((y_true - y_pred) ** 2))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "r2": float(r2_score(y_true, y_pred)),
        "spearman": float(spearmanr(y_true, y_pred).statistic),
        "n": int(len(y_true)),
    }


def load_split(name: str):
    df = pd.read_csv(ROOT / f"data/processed/{name}.csv")
    df = df[df["SMILES"].notna()].copy()
    y = df["logS"].astype(float).values
    y_bin = np.where(y >= -3.0, 1.0, np.where(y <= -5.0, 0.0, np.nan))
    return df, y, y_bin


def make_loader(ds: CAMVDataset, batch_size: int, shuffle: bool, workers: int):
    return DataLoader(
        ds,
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=workers,
        collate_fn=collate_graphs,
        pin_memory=True,
        persistent_workers=workers > 0,
    )


@torch.no_grad()
def predict(model, loader, device, y_mean, y_std):
    model.eval()
    means, logvars, logits = [], [], []
    for batch in loader:
        batch = to_device(batch, device)
        out = model(batch)
        means.append(out["mean"].cpu().numpy())
        logvars.append(out["logvar"].cpu().numpy())
        logits.append(out["logit"].cpu().numpy())
    mean = np.concatenate(means) * y_std + y_mean
    logvar = np.concatenate(logvars)
    logit = np.concatenate(logits)
    return mean, logvar, logit


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", choices=["whole", "whole_desc", "full"], default="full")
    ap.add_argument("--pretrained", default=None)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=150)
    ap.add_argument("--patience", type=int, default=25)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--hidden", type=int, default=192)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--weight-decay", type=float, default=1e-5)
    ap.add_argument("--bin-weight", type=float, default=0.2)
    ap.add_argument("--loss", choices=["nll", "mse"], default="nll",
                    help="nll: Gaussian NLL; mse: MSE + 0.1*NLL (better point accuracy)")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--distill-csv", default=None,
                    help="CSV with SMILES,teacher_logS for virtual distillation")
    ap.add_argument("--distill-weight", type=float, default=0.1)
    ap.add_argument("--use-fp", action="store_true",
                    help="add the Chemprop ensemble fingerprint as a fourth view")
    ap.add_argument("--fp-dir", default="data/processed/camv_fp")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    set_seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    use_frag = args.variant == "full"
    use_desc = args.variant in {"whole_desc", "full"}

    train_df, train_y, train_bin = load_split("train")
    valid_df, valid_y, valid_bin = load_split("valid")
    test_df, test_y, test_bin = load_split("test")
    print(
        f"train {len(train_df)} valid {len(valid_df)} test {len(test_df)} "
        f"| variant={args.variant} desc={use_desc} frag={use_frag}",
        flush=True,
    )

    def load_fp_map(name: str):
        p = ROOT / args.fp_dir / f"{name}.csv"
        if not p.exists():
            print(f"WARNING: fingerprint file missing: {p}", flush=True)
            return None
        df = pd.read_csv(p)
        cols = [c for c in df.columns if c.startswith("fp_")]
        return {
            str(s): df.iloc[i][cols].values.astype(np.float32)
            for i, s in enumerate(df["SMILES"])
        }

    fp_train = load_fp_map("train") if args.use_fp else None
    fp_valid = load_fp_map("valid") if args.use_fp else None
    fp_test = load_fp_map("test") if args.use_fp else None

    t0 = time.time()
    train_ds = CAMVDataset(train_df["SMILES"].tolist(), train_y, train_bin, fp_map=fp_train)
    valid_ds = CAMVDataset(valid_df["SMILES"].tolist(), valid_y, valid_bin, fp_map=fp_valid)
    test_ds = CAMVDataset(test_df["SMILES"].tolist(), test_y, test_bin, fp_map=fp_test)
    print(f"featurized in {time.time() - t0:.1f}s", flush=True)

    desc_train = np.stack([g.desc for g in train_ds.items])
    desc_mean = desc_train.mean(axis=0).astype(np.float32)
    desc_std = desc_train.std(axis=0).astype(np.float32)
    desc_std[desc_std < 1e-6] = 1.0
    y_mean = float(np.mean(train_y))
    y_std = float(np.std(train_y))

    model = CAMVNet(
        hidden=args.hidden,
        layers=args.layers,
        dropout=0.1,
        use_frag=use_frag,
        use_desc=use_desc,
        use_fp=args.use_fp,
    ).to(device)
    with torch.no_grad():
        model.desc_mean.copy_(torch.from_numpy(desc_mean))
        model.desc_std.copy_(torch.from_numpy(desc_std))

    if args.pretrained:
        ckpt = torch.load(ROOT / args.pretrained, map_location="cpu", weights_only=False)
        model.whole.load_state_dict(ckpt["encoder"])
        if use_frag:
            model.frag.load_state_dict(ckpt["encoder"])
        print(f"initialized encoders from {args.pretrained}", flush=True)

    opt = torch.optim.AdamW(
        model.parameters(), lr=args.lr, weight_decay=args.weight_decay
    )
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(
        opt, mode="min", factor=0.5, patience=8, min_lr=1e-5
    )

    train_loader = make_loader(train_ds, args.batch_size, True, args.workers)
    valid_loader = make_loader(valid_ds, args.batch_size, False, args.workers)
    test_loader = make_loader(test_ds, args.batch_size, False, args.workers)

    distill_loader = None
    if args.distill_csv and args.distill_weight > 0:
        ddf = pd.read_csv(ROOT / args.distill_csv)
        ddf = ddf[ddf["teacher_logS"].notna()].copy()
        print(f"Distillation set: {len(ddf)} virtual conjugates", flush=True)
        distill_ds = CAMVDataset(
            ddf["SMILES"].astype(str).tolist(),
            ddf["teacher_logS"].astype(float).values,
            np.full(len(ddf), np.nan),
            fp_map=load_fp_map("virtual") if args.use_fp else None,
        )
        distill_loader = make_loader(distill_ds, args.batch_size, True, args.workers)

    best_rmse = float("inf")
    best_state = None
    best_epoch = -1
    bad = 0
    history = []

    for epoch in range(1, args.epochs + 1):
        model.train()
        t_epoch = time.time()
        total, n = 0.0, 0
        distill_iter = iter(distill_loader) if distill_loader is not None else None
        for batch in train_loader:
            batch = to_device(batch, device)
            y = batch["y"]
            yb = batch["y_bin"]
            out = model(batch)
            yn = (y - y_mean) / y_std
            nll = 0.5 * (out["logvar"] + (yn - out["mean"]) ** 2 / out["logvar"].exp())
            if args.loss == "mse":
                loss = F.mse_loss(out["mean"], yn) + 0.1 * nll.mean()
            else:
                loss = nll.mean()
            mask = torch.isfinite(yb)
            if mask.any():
                loss = loss + args.bin_weight * F.binary_cross_entropy_with_logits(
                    out["logit"][mask], yb[mask]
                )
            if distill_iter is not None:
                try:
                    vb = next(distill_iter)
                except StopIteration:
                    distill_iter = iter(distill_loader)
                    vb = next(distill_iter)
                vb = to_device(vb, device)
                teacher = (vb["y"] - y_mean) / y_std
                vout = model(vb)
                loss = loss + args.distill_weight * F.mse_loss(vout["mean"], teacher)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            opt.step()
            total += loss.item() * y.size(0)
            n += y.size(0)

        valid_pred, _, _ = predict(model, valid_loader, device, y_mean, y_std)
        vm = regression_metrics(valid_y, valid_pred)
        sched.step(vm["rmse"])
        history.append({"epoch": epoch, "train_loss": total / max(n, 1), **vm})
        dt = time.time() - t_epoch
        print(
            f"epoch {epoch:3d} loss {total / max(n, 1):.4f} "
            f"valid RMSE {vm['rmse']:.4f} R2 {vm['r2']:.3f} "
            f"rho {vm['spearman']:.3f} ({dt:.1f}s)",
            flush=True,
        )
        if vm["rmse"] < best_rmse - 1e-4:
            best_rmse = vm["rmse"]
            best_epoch = epoch
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            bad = 0
        else:
            bad += 1
            if bad >= args.patience:
                print(f"early stop at epoch {epoch} (best {best_epoch})", flush=True)
                break

    if best_state is not None:
        model.load_state_dict(best_state)
    test_pred, test_logvar, test_logit = predict(model, test_loader, device, y_mean, y_std)
    test_metrics = regression_metrics(test_y, test_pred)
    valid_pred, _, _ = predict(model, valid_loader, device, y_mean, y_std)
    valid_metrics = regression_metrics(valid_y, valid_pred)

    run_name = args.out or (
        f"models/camv/{args.variant}"
        + ("_ssl" if args.pretrained else "")
        + f"_seed{args.seed}.pt"
    )
    out_path = ROOT / run_name
    out_path.parent.mkdir(parents=True, exist_ok=True)
    torch.save(
        {
            "model": model.state_dict(),
            "config": {
                "variant": args.variant,
                "use_frag": use_frag,
                "use_desc": use_desc,
                "use_fp": args.use_fp,
                "hidden": args.hidden,
                "layers": args.layers,
                "pretrained": args.pretrained,
                "seed": args.seed,
                "loss": args.loss,
                "distill_csv": args.distill_csv,
                "distill_weight": args.distill_weight,
            },
            "desc_mean": desc_mean,
            "desc_std": desc_std,
            "y_mean": y_mean,
            "y_std": y_std,
            "best_epoch": best_epoch,
            "test_metrics": test_metrics,
            "valid_metrics": valid_metrics,
            "history": history,
        },
        out_path,
    )

    summary = {
        "variant": args.variant,
        "pretrained": args.pretrained,
        "use_fp": args.use_fp,
        "seed": args.seed,
        "loss": args.loss,
        "distill_csv": args.distill_csv,
        "distill_weight": args.distill_weight,
        "best_epoch": best_epoch,
        "valid": valid_metrics,
        "test": test_metrics,
        "run": str(out_path),
    }
    metrics_dir = ROOT / "results/metrics"
    metrics_dir.mkdir(parents=True, exist_ok=True)
    tag = out_path.stem
    (metrics_dir / f"camv_{tag}.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
