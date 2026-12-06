#!/usr/bin/env python3
"""Self-supervised masked-atom pretraining of the CAMV graph encoder on virtual conjugates.

This is the "virtual data" half of the data fusion: the 882k enumerated conjugates
provide chemical-structure coverage, but NO labels. We learn atom-level chemical
context by masking 15% of atoms and predicting the masked element.

Run
---
python scripts/40_pretrain_camv.py --n 30000 --epochs 5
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
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from camv_core import (  # noqa: E402
    N_ELEMENTS,
    MaskedAtomPretrainer,
    PretrainDataset,
    collate_pretrain,
)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30000, help="virtual conjugates to pretrain on")
    ap.add_argument("--epochs", type=int, default=5)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--hidden", type=int, default=192)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--mask-rate", type=float, default=0.15)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--smiles-csv", default="data/processed/merged_large_conjugates.csv")
    ap.add_argument("--out", default="models/camv/pretrained_encoder.pt")
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    df = pd.read_csv(ROOT / args.smiles_csv, usecols=["SMILES"])
    if args.n and args.n < len(df):
        df = df.sample(n=args.n, random_state=args.seed)
    smiles = df["SMILES"].astype(str).tolist()
    print(f"Pretraining on {len(smiles)} virtual conjugates", flush=True)

    ds = PretrainDataset(smiles)
    loader = DataLoader(
        ds,
        batch_size=args.batch_size,
        shuffle=True,
        num_workers=args.workers,
        collate_fn=collate_pretrain,
        pin_memory=True,
        drop_last=True,
        persistent_workers=args.workers > 0,
    )

    model = MaskedAtomPretrainer(hidden=args.hidden, layers=args.layers).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs)

    best_acc = 0.0
    history = []
    for epoch in range(1, args.epochs + 1):
        model.train()
        t0 = time.time()
        total_loss, total_correct, total_masked = 0.0, 0, 0
        for step, batch in enumerate(loader):
            x = batch["x"].to(device, non_blocking=True)
            edge_index = batch["edge_index"].to(device, non_blocking=True)
            edge_attr = batch["edge_attr"].to(device, non_blocking=True)
            batch_idx = batch["batch"].to(device, non_blocking=True)
            n_mols = batch["n_mols"]

            targets = x[:, :N_ELEMENTS].argmax(dim=1)
            masked = (torch.rand(x.size(0), device=device) < args.mask_rate)
            if masked.sum() == 0:
                continue
            x_in = x.clone()
            x_in[masked] = 0.0
            logits = model(x_in, edge_index, edge_attr, batch_idx, n_mols, masked.float())
            loss = F.cross_entropy(logits[masked], targets[masked])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            opt.step()

            with torch.no_grad():
                correct = (logits[masked].argmax(dim=1) == targets[masked]).sum().item()
            total_loss += loss.item() * int(masked.sum())
            total_correct += int(correct)
            total_masked += int(masked.sum())
            if (step + 1) % 100 == 0:
                print(
                    f"  epoch {epoch} step {step + 1}/{len(loader)} "
                    f"loss {total_loss / max(total_masked, 1):.4f} "
                    f"masked-acc {total_correct / max(total_masked, 1):.3f}",
                    flush=True,
                )
        sched.step()
        acc = total_correct / max(total_masked, 1)
        avg_loss = total_loss / max(total_masked, 1)
        dt = time.time() - t0
        history.append({"epoch": epoch, "loss": avg_loss, "masked_acc": acc, "seconds": dt})
        print(
            f"epoch {epoch}: loss {avg_loss:.4f} masked-acc {acc:.3f} ({dt:.1f}s)",
            flush=True,
        )
        if acc > best_acc:
            best_acc = acc
            out = ROOT / args.out
            out.parent.mkdir(parents=True, exist_ok=True)
            torch.save(
                {
                    "encoder": model.encoder.state_dict(),
                    "config": {
                        "hidden": args.hidden,
                        "layers": args.layers,
                        "n_pretrain": len(smiles),
                        "mask_rate": args.mask_rate,
                    },
                    "best_masked_acc": best_acc,
                    "history": history,
                },
                out,
            )
            print(f"  saved {out}", flush=True)

    (ROOT / "results/metrics/camv_pretrain_history.json").write_text(
        json.dumps(history, indent=2), encoding="utf-8"
    )
    print(f"Best masked-atom accuracy: {best_acc:.3f}")


if __name__ == "__main__":
    main()
