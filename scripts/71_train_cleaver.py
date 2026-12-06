#!/usr/bin/env python3
"""Train CLEAVER prototype: cleavage-aware assembly model."""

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
from sklearn.metrics import accuracy_score, f1_score
from torch.utils.data import DataLoader, Dataset

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from cleaver_core import CleaverGraph, CleaverNet, build_cleaver_graph, collate_cleaver  # noqa: E402

RELEASE = {
    "A_amide_carbonate": 1.0, "B_ester_carbonate": 2.0, "C_amide_ester": 2.0,
    "D_ester_ester": 2.0, "E_amide_carbamate": 0.0, "F_ester_carbamate": 2.0,
}


def stability_label(x) -> float:
    if x is True or str(x).lower() == "true":
        return 0.0
    if x is False or str(x).lower() == "false":
        return 1.0
    return float("nan")


class DS(Dataset):
    def __init__(self, items): self.items = items
    def __len__(self): return len(self.items)
    def __getitem__(self, i): return self.items[i]


def aq(split):
    df = pd.read_csv(ROOT / f"data/processed/{split}.csv")
    df = df[df.SMILES.notna()]
    out = []
    for _, r in df.iterrows():
        g = build_cleaver_graph(r.SMILES, {"logS": r.logS})
        if g is not None:
            out.append(g)
    return out


def virtual(n, seed):
    df = pd.read_csv(ROOT / "data/processed/merged_large_conjugates.csv")
    if n and n < len(df):
        df = df.sample(n=n, random_state=seed)
    out = []
    for _, r in df.iterrows():
        g = build_cleaver_graph(r.SMILES, {
            "architecture": r.architecture, "msa2_linkage": r.msa2_linkage,
            "sn38_linkage": r.sn38_linkage, "lactonization_risk": r.lactonization_risk,
            "release_class": RELEASE.get(str(r.architecture), float("nan")),
            "stability_label": stability_label(r.lactonization_risk),
        })
        if g is not None:
            out.append(g)
    return out


def to_dev(b, dev):
    return {k: v.to(dev) if torch.is_tensor(v) else v for k, v in b.items()}


@torch.no_grad()
def evaluate(model, loader, dev):
    model.eval()
    sol_p, sol_y, rel_p, rel_y, stab_p, stab_y = [], [], [], [], [], []
    cleav_p, cleav_y = [], []
    for b in loader:
        b = to_dev(b, dev)
        o = model(b)
        m = torch.isfinite(b["y_logS"])
        if m.any():
            sol_p.append(o["sol_mean"][m].cpu().numpy()); sol_y.append(b["y_logS"][m].cpu().numpy())
        m = torch.isfinite(b["y_release"])
        if m.any():
            rel_p.append(o["release_logits"][m].argmax(-1).cpu().numpy()); rel_y.append(b["y_release"][m].long().cpu().numpy())
        m = torch.isfinite(b["y_stability"])
        if m.any():
            stab_p.append((torch.sigmoid(o["stability_logit"][m]) > 0.5).long().cpu().numpy())
            stab_y.append(b["y_stability"][m].long().cpu().numpy())
        m = b["cleav_label"] >= 0
        if m.any():
            cleav_p.append(o["cleav_logits"][m].argmax(-1).cpu().numpy())
            cleav_y.append(b["cleav_label"][m].cpu().numpy())
    out = {}
    if sol_p:
        p = np.concatenate(sol_p); y = np.concatenate(sol_y)
        out["sol_rmse"] = float(np.sqrt(np.mean((p - y) ** 2)))
    if rel_p:
        p = np.concatenate(rel_p); y = np.concatenate(rel_y)
        out["release_acc"] = float(accuracy_score(y, p))
        out["release_f1"] = float(f1_score(y, p, average="macro"))
    if stab_p:
        out["stability_acc"] = float(accuracy_score(np.concatenate(stab_y), np.concatenate(stab_p)))
    if cleav_p:
        p = np.concatenate(cleav_p); y = np.concatenate(cleav_y)
        out["cleavage_acc"] = float(accuracy_score(y, p))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--virtual-n", type=int, default=20000)
    ap.add_argument("--epochs", type=int, default=15)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--hidden", type=int, default=128)
    ap.add_argument("--out", default="models/cleaver_proto.pt")
    args = ap.parse_args()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    t0 = time.time()
    tr = aq("train"); va = aq("valid"); te = aq("test")
    vir = virtual(args.virtual_n, 0)
    n_val = min(2000, max(200, int(0.1 * len(vir))))
    vir_tr, vir_va = vir[:-n_val], vir[-n_val:]
    print(f"Aq {len(tr)}/{len(va)}/{len(te)}; virtual {len(vir_tr)}/{len(vir_va)} ({time.time()-t0:.0f}s)", flush=True)

    train = tr + vir_tr
    tl = DataLoader(DS(train), batch_size=args.batch_size, shuffle=True,
                    num_workers=args.workers, collate_fn=collate_cleaver, pin_memory=True)
    val_aq = DataLoader(DS(va), batch_size=args.batch_size, shuffle=False,
                        num_workers=args.workers, collate_fn=collate_cleaver)
    val_vir = DataLoader(DS(vir_va), batch_size=args.batch_size, shuffle=False,
                         num_workers=args.workers, collate_fn=collate_cleaver)
    test_aq = DataLoader(DS(te), batch_size=args.batch_size, shuffle=False,
                         num_workers=args.workers, collate_fn=collate_cleaver)

    model = CleaverNet(hidden=args.hidden, layers=3, n_transformer=1).to(dev)
    print("params", sum(p.numel() for p in model.parameters()) / 1e6, "M", flush=True)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, mode="min", factor=0.5, patience=3, min_lr=1e-5)
    best = float("inf"); best_state = None; hist = []
    for ep in range(1, args.epochs + 1):
        model.train(); total = 0.0; n = 0
        for b in tl:
            b = to_dev(b, dev); o = model(b)
            loss = torch.tensor(0.0, device=dev)
            m = torch.isfinite(b["y_logS"])
            if m.any():
                y = b["y_logS"][m]; mu = o["sol_mean"][m]; lv = o["sol_logvar"][m]
                loss = loss + 0.5 * (lv + (y - mu) ** 2 / lv.exp()).mean()
            m = torch.isfinite(b["y_release"])
            if m.any():
                loss = loss + 0.5 * F.cross_entropy(o["release_logits"][m], b["y_release"][m].long())
            m = torch.isfinite(b["y_stability"])
            if m.any():
                loss = loss + 0.5 * F.binary_cross_entropy_with_logits(o["stability_logit"][m], b["y_stability"][m])
            m = b["cleav_label"] >= 0
            if m.any():
                loss = loss + 0.3 * F.cross_entropy(o["cleav_logits"][m], b["cleav_label"][m])
            opt.zero_grad(set_to_none=True); loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0); opt.step()
            total += loss.item() * b["n_mols"]; n += b["n_mols"]
        ev = evaluate(model, val_aq, dev); vv = evaluate(model, val_vir, dev)
        score = ev.get("sol_rmse", 9.9) + 0.5 * (1 - vv.get("release_acc", 0)) + 0.3 * (1 - vv.get("stability_acc", 0))
        sched.step(score)
        hist.append({"epoch": ep, "loss": total / n, **{f"aq_{k}": v for k, v in ev.items()}, **{f"vir_{k}": v for k, v in vv.items()}})
        print(f"ep {ep:2d} loss {total/n:.4f} aq {ev} vir {vv}", flush=True)
        if score < best - 1e-4:
            best = score; best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
    if best_state:
        model.load_state_dict(best_state)
    test = evaluate(model, test_aq, dev)
    print("TEST", test, flush=True)
    torch.save({"model": model.state_dict(),
                "config": {"hidden": args.hidden, "layers": 3, "n_transformer": 1},
                "history": hist, "test": test}, ROOT / args.out)
    (ROOT / "results/metrics/cleaver_test.json").write_text(
        json.dumps({"test": test, "history": hist}, indent=2), encoding="utf-8")
    print("saved", args.out, flush=True)


if __name__ == "__main__":
    main()
