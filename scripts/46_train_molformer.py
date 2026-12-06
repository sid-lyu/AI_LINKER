#!/usr/bin/env python3
"""Fine-tune MolFormer-XL (SMILES foundation model) on AqSolDB solubility.

MolFormer-XL is a 44M-parameter linear-attention SMILES transformer pretrained
on ~1.1B molecules. We fine-tune a regression head on AqSolDB and evaluate on
the same scaffold-disjoint test split used by the other models.

Run
---
python scripts/46_train_molformer.py --epochs 20 --batch-size 32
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
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, r2_score
from torch.utils.data import Dataset, DataLoader
from transformers import AutoModelForSequenceClassification, AutoTokenizer

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / "models/molformer"


class SolubilityDataset(Dataset):
    def __init__(self, smiles, y, tokenizer, max_length=202):
        self.smiles = [str(s) for s in smiles]
        self.y = np.asarray(y, dtype=np.float32)
        self.tokenizer = tokenizer
        self.max_length = max_length
        self.enc = tokenizer(
            self.smiles,
            truncation=True,
            max_length=max_length,
            padding=False,
            return_attention_mask=True,
        )

    def __len__(self):
        return len(self.smiles)

    def __getitem__(self, idx):
        return {
            "input_ids": torch.tensor(self.enc["input_ids"][idx], dtype=torch.long),
            "attention_mask": torch.tensor(self.enc["attention_mask"][idx], dtype=torch.long),
            "y": torch.tensor(self.y[idx], dtype=torch.float),
        }


def collate(batch, pad_id):
    max_len = max(b["input_ids"].numel() for b in batch)
    input_ids, attn, ys = [], [], []
    for b in batch:
        n = b["input_ids"].numel()
        input_ids.append(torch.cat([b["input_ids"], torch.full((max_len - n,), pad_id, dtype=torch.long)]))
        attn.append(torch.cat([b["attention_mask"], torch.zeros(max_len - n, dtype=torch.long)]))
        ys.append(b["y"])
    return {
        "input_ids": torch.stack(input_ids),
        "attention_mask": torch.stack(attn),
        "y": torch.stack(ys),
    }


def metrics(y_true, y_pred):
    y_true = np.asarray(y_true, float)
    y_pred = np.asarray(y_pred, float)
    return {
        "n": int(len(y_true)),
        "rmse": float(np.sqrt(np.mean((y_true - y_pred) ** 2))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "r2": float(r2_score(y_true, y_pred)),
        "spearman": float(spearmanr(y_true, y_pred).statistic),
    }


@torch.no_grad()
def predict(model, loader, device):
    model.eval()
    preds = []
    for batch in loader:
        batch = {k: v.to(device) for k, v in batch.items()}
        preds.append(model(input_ids=batch["input_ids"], attention_mask=batch["attention_mask"]).logits.squeeze(-1).cpu().numpy())
    return np.concatenate(preds)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=20)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--lr", type=float, default=2e-5)
    ap.add_argument("--weight-decay", type=float, default=0.01)
    ap.add_argument("--max-length", type=int, default=202)
    ap.add_argument("--patience", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="models/molformer_solubility.pt")
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    tokenizer = AutoTokenizer.from_pretrained(str(MODEL_DIR), trust_remote_code=True)
    model = AutoModelForSequenceClassification.from_pretrained(
        str(MODEL_DIR), num_labels=1, trust_remote_code=True, ignore_mismatched_sizes=True
    ).to(device)
    print(f"MolFormer params: {sum(p.numel() for p in model.parameters())/1e6:.1f}M", flush=True)

    def load_split(name):
        df = pd.read_csv(ROOT / f"data/processed/{name}.csv")
        df = df[df["SMILES"].notna()].reset_index(drop=True)
        return df

    train_df, valid_df, test_df = load_split("train"), load_split("valid"), load_split("test")
    train_ds = SolubilityDataset(train_df["SMILES"], train_df["logS"], tokenizer, args.max_length)
    valid_ds = SolubilityDataset(valid_df["SMILES"], valid_df["logS"], tokenizer, args.max_length)
    test_ds = SolubilityDataset(test_df["SMILES"], test_df["logS"], tokenizer, args.max_length)
    pad_id = tokenizer.pad_token_id or 0
    train_loader = DataLoader(train_ds, batch_size=args.batch_size, shuffle=True, collate_fn=lambda b: collate(b, pad_id), num_workers=0)
    valid_loader = DataLoader(valid_ds, batch_size=args.batch_size, shuffle=False, collate_fn=lambda b: collate(b, pad_id), num_workers=0)
    test_loader = DataLoader(test_ds, batch_size=args.batch_size, shuffle=False, collate_fn=lambda b: collate(b, pad_id), num_workers=0)

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs)
    best_rmse, best_state, best_epoch, bad = float("inf"), None, -1, 0
    history = []

    for epoch in range(1, args.epochs + 1):
        model.train()
        t0 = time.time()
        total, n = 0.0, 0
        for batch in train_loader:
            batch = {k: v.to(device) for k, v in batch.items()}
            out = model(input_ids=batch["input_ids"], attention_mask=batch["attention_mask"]).logits.squeeze(-1)
            loss = F.mse_loss(out, batch["y"])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            total += loss.item() * batch["y"].size(0)
            n += batch["y"].size(0)
        sched.step()
        valid_pred = predict(model, valid_loader, device)
        vm = metrics(valid_df["logS"].values, valid_pred)
        history.append({"epoch": epoch, "train_mse": total / max(n, 1), **vm})
        dt = time.time() - t0
        print(
            f"epoch {epoch:2d} train_mse {total/max(n,1):.4f} "
            f"valid RMSE {vm['rmse']:.4f} R2 {vm['r2']:.3f} rho {vm['spearman']:.3f} ({dt:.1f}s)",
            flush=True,
        )
        if vm["rmse"] < best_rmse - 1e-4:
            best_rmse, best_epoch, bad = vm["rmse"], epoch, 0
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= args.patience:
                print(f"early stop at epoch {epoch} (best {best_epoch})", flush=True)
                break

    if best_state is not None:
        model.load_state_dict(best_state)
    test_pred = predict(model, test_loader, device)
    test_metrics = metrics(test_df["logS"].values, test_pred)
    out_path = ROOT / args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    torch.save(
        {
            "model": model.state_dict(),
            "config": {
                "base": str(MODEL_DIR),
                "max_length": args.max_length,
                "seed": args.seed,
                "lr": args.lr,
                "epochs": args.epochs,
            },
            "best_epoch": best_epoch,
            "valid_metrics": metrics(valid_df["logS"].values, predict(model, valid_loader, device)),
            "test_metrics": test_metrics,
            "history": history,
        },
        out_path,
    )
    (ROOT / "results/metrics/molformer_test_metrics.json").write_text(
        json.dumps({"best_epoch": best_epoch, "test": test_metrics, "history": history}, indent=2),
        encoding="utf-8",
    )
    print(json.dumps({"best_epoch": best_epoch, "test": test_metrics}, indent=2), flush=True)


if __name__ == "__main__":
    main()
