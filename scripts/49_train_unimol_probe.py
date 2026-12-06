#!/usr/bin/env python3
"""Train a lightweight probe on frozen Uni-Mol embeddings.

Protocol: train on AqSolDB train, early-stop on valid, report test. The external
benchmark is never used for training.

Run
---
python scripts/49_train_unimol_probe.py --model unimolv1
python scripts/49_train_unimol_probe.py --model unimolv2
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, r2_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
TASKS = ["lp_water", "lp_all_binary", "combined_primary", "combined_sens_both"]


def load_npz(path):
    d = np.load(path, allow_pickle=True)
    return d["smiles"], d["emb"].astype(np.float32), d["logS"].astype(np.float32)


class MLP(nn.Module):
    def __init__(self, d_in, hidden=256, dropout=0.15):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, x):
        return self.net(x).squeeze(-1)


def metrics(y, p):
    return {
        "n": int(len(y)),
        "rmse": float(np.sqrt(np.mean((y - p) ** 2))),
        "mae": float(mean_absolute_error(y, p)),
        "r2": float(r2_score(y, p)),
        "spearman": float(spearmanr(y, p).statistic),
    }


def bootstrap_auc(y, score, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    pos, neg = score[y == 1], score[y == 0]
    vals = np.empty(n_boot)
    for i in range(n_boot):
        ps = rng.choice(pos, len(pos), replace=True)
        ns = rng.choice(neg, len(neg), replace=True)
        vals[i] = np.mean((ps[:, None] > ns[None, :]) + 0.5 * (ps[:, None] == ns[None, :]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="unimolv1", choices=["unimolv1", "unimolv2"])
    ap.add_argument("--hidden", type=int, default=256)
    ap.add_argument("--epochs", type=int, default=300)
    ap.add_argument("--patience", type=int, default=30)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    base = ROOT / "data/processed/unimol" / args.model
    tr_s, tr_e, tr_y = load_npz(base / "train.npz")
    va_s, va_e, va_y = load_npz(base / "valid.npz")
    te_s, te_e, te_y = load_npz(base / "test.npz")

    # Identify failed 3D conformers (zero embedding).
    tr_ok = np.linalg.norm(tr_e, axis=1) > 1e-6
    va_ok = np.linalg.norm(va_e, axis=1) > 1e-6
    te_ok = np.linalg.norm(te_e, axis=1) > 1e-6
    print(f"{args.model}: failed conformers train {np.sum(~tr_ok)}/{len(tr_ok)} "
          f"valid {np.sum(~va_ok)}/{len(va_ok)} test {np.sum(~te_ok)}/{len(te_ok)}", flush=True)

    mean = tr_e[tr_ok].mean(0)
    std = tr_e[tr_ok].std(0)
    std[std < 1e-6] = 1.0
    tr_x = (tr_e - mean) / std
    va_x = (va_e - mean) / std
    te_x = (te_e - mean) / std
    tr_x = np.clip(tr_x, -8, 8)
    va_x = np.clip(va_x, -8, 8)
    te_x = np.clip(te_x, -8, 8)

    # Drop failed train rows; impute failed valid/test with mean (zero after scaling).
    tr_x, tr_y = tr_x[tr_ok], tr_y[tr_ok]
    model = MLP(tr_x.shape[1], args.hidden).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, mode="min", factor=0.5, patience=10)

    Xtr = torch.from_numpy(tr_x).to(device)
    ytr = torch.from_numpy(tr_y).to(device)
    Xva = torch.from_numpy(va_x).to(device)
    yva = torch.from_numpy(va_y).to(device)
    n = len(Xtr)
    best_rmse, best_state, best_epoch, bad = float("inf"), None, -1, 0

    for epoch in range(1, args.epochs + 1):
        model.train()
        perm = torch.randperm(n, device=device)
        total = 0.0
        for i in range(0, n, args.batch_size):
            idx = perm[i:i + args.batch_size]
            pred = model(Xtr[idx])
            loss = F.mse_loss(pred, ytr[idx])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
            total += loss.item() * len(idx)
        model.eval()
        with torch.no_grad():
            vp = model(Xva).cpu().numpy()
        vm = metrics(va_y, vp)
        sched.step(vm["rmse"])
        if epoch % 20 == 0 or epoch == 1:
            print(f"epoch {epoch:3d} loss {total/n:.4f} valid RMSE {vm['rmse']:.4f} "
                  f"rho {vm['spearman']:.3f}", flush=True)
        if vm["rmse"] < best_rmse - 1e-4:
            best_rmse, best_epoch, bad = vm["rmse"], epoch, 0
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= args.patience:
                print(f"early stop at {epoch} (best {best_epoch})", flush=True)
                break

    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    with torch.no_grad():
        te_pred = model(torch.from_numpy(te_x).to(device)).cpu().numpy()
    test_metrics = metrics(te_y, te_pred)
    print("test", test_metrics, flush=True)

    out = ROOT / f"models/unimol_probe_{args.model}.pt"
    torch.save({
        "model": model.state_dict(),
        "config": {"model": args.model, "hidden": args.hidden, "seed": args.seed},
        "mean": mean, "std": std, "best_epoch": best_epoch, "test_metrics": test_metrics,
    }, out)

    # Benchmark v2 + candidates.
    bench_s, bench_e, _ = load_npz(base / "benchmark.npz")
    bench_x = np.clip((bench_e - mean) / std, -8, 8)
    with torch.no_grad():
        bench_pred = model(torch.from_numpy(bench_x).to(device)).cpu().numpy()
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[bench["smiles"].notna()].copy().reset_index(drop=True)
    bench["unimol_logS"] = bench_pred
    old = pd.read_csv(ROOT / "results/predictions/linker_payload_benchmark_v2_predictions.csv")
    bench = bench.merge(old[["name", "chemprop_logS", "xgboost_logS", "esol_logS", "clogp"]],
                        on="name", how="left")
    bench.to_csv(ROOT / f"results/predictions/unimol_{args.model}_benchmark.csv", index=False)

    rows = []
    for task in TASKS:
        if task not in bench.columns:
            continue
        sub = bench[bench[task].notna()]
        yt = sub[task].astype(int).values
        for name, col in [("unimol", "unimol_logS"), ("chemprop", "chemprop_logS"), ("clogp", "clogp")]:
            score = sub[col].values.astype(float)
            if name == "clogp":
                score = -score
            auc = roc_auc_score(yt, score) if len(set(yt)) == 2 else np.nan
            lo, hi = bootstrap_auc(yt, score) if len(set(yt)) == 2 else (np.nan, np.nan)
            pos, neg = score[yt == 1], score[yt == 0]
            pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
            rows.append({"task": task, "model": name, "auc": auc, "auc_lo95": lo,
                         "auc_hi95": hi, "pairwise": float(np.mean(pairs)) if pairs else np.nan,
                         "n_pairs": len(pairs)})
    task_df = pd.DataFrame(rows)
    task_df.to_csv(ROOT / f"results/metrics/unimol_{args.model}_benchmark_tasks.csv", index=False)

    # Candidate predictions.
    for name in ["pilot", "expanded", "beam", "mini"]:
        p = base / f"{name}.npz"
        if not p.exists():
            continue
        s, e, _ = load_npz(p)
        x = np.clip((e - mean) / std, -8, 8)
        with torch.no_grad():
            pred = model(torch.from_numpy(x).to(device)).cpu().numpy()
        df = pd.DataFrame({"SMILES": s, f"unimol_{args.model}_logS": pred})
        df.to_csv(ROOT / f"results/predictions/unimol_{args.model}_{name}.csv", index=False)

    report = [
        f"# Uni-Mol probe: {args.model}",
        "",
        f"- Failed conformers: train {int(np.sum(~tr_ok))}/{len(tr_ok)}, "
        f"valid {int(np.sum(~va_ok))}/{len(va_ok)}, test {int(np.sum(~te_ok))}/{len(te_ok)}",
        f"- Best epoch: {best_epoch}",
        "",
        "## AqSolDB test",
        "",
        "| model | RMSE | MAE | R2 | Spearman |",
        "|---|---:|---:|---:|---:|",
        f"| Uni-Mol ({args.model}) | {test_metrics['rmse']:.3f} | {test_metrics['mae']:.3f} | "
        f"{test_metrics['r2']:.3f} | {test_metrics['spearman']:.3f} |",
        "| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |",
        "",
        "## Benchmark v2",
        "",
        "| task | model | AUC (95% CI) | pairs |",
        "|---|---|---:|---:|",
    ]
    for _, r in task_df.sort_values(["task", "auc"], ascending=[True, False]).iterrows():
        report.append(f"| {r['task']} | {r['model']} | {r['auc']:.3f} "
                      f"[{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | {int(r['n_pairs'])} |")
    (ROOT / f"reports/unimol_{args.model}_probe.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(task_df.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
