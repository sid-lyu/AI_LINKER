#!/usr/bin/env python3
"""Ensemble / blend CAMV-Net checkpoints with Chemprop and evaluate.

This is the practical screening model: CAMV provides a fragment-aware,
uncertainty-aware view; Chemprop provides the strongest single out-of-domain
baseline. We choose the blend weight on AqSolDB validation, never on the
external benchmark.

Run
---
python scripts/44_ensemble_camv.py \
  --checkpoints models/camv/whole_desc_seed0.pt models/camv/full_ssl_seed0.pt
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, r2_score, roc_auc_score
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from camv_core import CAMVDataset, CAMVNet, collate_graphs  # noqa: E402

TASKS = [
    "lp_water",
    "lp_all_binary",
    "combined_primary",
    "combined_sens_irino",
    "combined_sens_dts",
    "combined_sens_both",
]
TASK_LABELS = {
    "lp_water": "LP water",
    "lp_all_binary": "LP all aqueous",
    "combined_primary": "Combined primary",
    "combined_sens_irino": "Combined + irinotecan",
    "combined_sens_dts": "Combined + DTS-108",
    "combined_sens_both": "Combined + both",
}


def load_models(paths, device):
    out = []
    for p in paths:
        ckpt = torch.load(ROOT / p, map_location="cpu", weights_only=False)
        cfg = ckpt["config"]
        m = CAMVNet(
            hidden=cfg["hidden"],
            layers=cfg["layers"],
            dropout=0.0,
            use_frag=cfg["use_frag"],
            use_desc=cfg["use_desc"],
            use_fp=cfg.get("use_fp", False),
        ).to(device)
        m.load_state_dict(ckpt["model"])
        m.eval()
        out.append((m, ckpt, p))
    return out


def load_fp_map(name: str, fp_dir: str = "data/processed/camv_fp"):
    p = ROOT / fp_dir / f"{name}.csv"
    if not p.exists():
        return None
    df = pd.read_csv(p)
    cols = [c for c in df.columns if c.startswith("fp_")]
    return {
        str(s): df.iloc[i][cols].values.astype(np.float32)
        for i, s in enumerate(df["SMILES"])
    }


@torch.no_grad()
def predict_all(models, smiles, device, batch_size=64, workers=4, fp_map=None):
    ds = CAMVDataset(
        smiles,
        np.full(len(smiles), np.nan),
        np.full(len(smiles), np.nan),
        fp_map=fp_map,
    )
    loader = DataLoader(
        ds,
        batch_size=batch_size,
        shuffle=False,
        num_workers=workers,
        collate_fn=collate_graphs,
        pin_memory=True,
    )
    means, vars_ = [], []
    for m, ckpt, _ in models:
        mm, vv = [], []
        for batch in loader:
            batch = {
                k: v.to(device) if torch.is_tensor(v) else v for k, v in batch.items()
            }
            out = m(batch)
            mm.append(out["mean"].cpu().numpy() * ckpt["y_std"] + ckpt["y_mean"])
            vv.append(np.exp(out["logvar"].cpu().numpy()))
        means.append(np.concatenate(mm))
        vars_.append(np.concatenate(vv))
    mean = np.mean(means, axis=0)
    var = np.mean(vars_, axis=0) + np.var(means, axis=0)
    return mean, np.sqrt(var)


def reg_metrics(y, p):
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


def task_auc(sub, task, col):
    y = sub[task].astype(int).values
    score = sub[col].values.astype(float)
    auc = roc_auc_score(y, score) if len(set(y)) == 2 else np.nan
    lo, hi = bootstrap_auc(y, score) if len(set(y)) == 2 else (np.nan, np.nan)
    pos, neg = score[y == 1], score[y == 0]
    pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
    return auc, lo, hi, float(np.mean(pairs)) if pairs else np.nan, len(pairs)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoints", nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out-report", default="reports/camv_ensemble.md")
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    models = load_models(args.checkpoints, device)
    print(f"Loaded {len(models)} CAMV checkpoints", flush=True)

    # --- AqSolDB valid/test predictions ---
    valid_df = pd.read_csv(ROOT / "data/processed/valid.csv")
    test_df = pd.read_csv(ROOT / "data/processed/test.csv")
    valid_df = valid_df[valid_df["SMILES"].notna()].reset_index(drop=True)
    test_df = test_df[test_df["SMILES"].notna()].reset_index(drop=True)
    valid_mean, valid_sd = predict_all(
        models, valid_df["SMILES"].tolist(), device, workers=args.workers,
        fp_map=load_fp_map("valid"),
    )
    test_mean, test_sd = predict_all(
        models, test_df["SMILES"].tolist(), device, workers=args.workers,
        fp_map=load_fp_map("test"),
    )
    assert len(valid_mean) == len(valid_df), (len(valid_mean), len(valid_df))
    assert len(test_mean) == len(test_df), (len(test_mean), len(test_df))

    # Chemprop predictions (generated with the same ensemble).
    cp_valid = pd.read_csv(ROOT / "results/predictions/chemprop_valid_pred.csv")
    cp_test = pd.read_csv(ROOT / "results/predictions/chemprop_test_pred.csv")
    valid_df["camv"] = valid_mean
    valid_df["camv_sd"] = valid_sd
    test_df["camv"] = test_mean
    test_df["camv_sd"] = test_sd
    valid_df = valid_df.merge(cp_valid[["ID", "logS"]].rename(columns={"logS": "chemprop"}), on="ID")
    test_df = test_df.merge(cp_test[["ID", "logS"]].rename(columns={"logS": "chemprop"}), on="ID")

    # Choose blend weight on validation.
    grid = np.linspace(0, 1, 21)
    scores = []
    for w in grid:
        p = w * valid_df["chemprop"].values + (1 - w) * valid_df["camv"].values
        scores.append(np.sqrt(np.mean((valid_df["logS"].values - p) ** 2)))
    best_w = float(grid[int(np.argmin(scores))])
    blend_valid = best_w * valid_df["chemprop"].values + (1 - best_w) * valid_df["camv"].values
    blend_test = best_w * test_df["chemprop"].values + (1 - best_w) * test_df["camv"].values

    results = {
        "camv_ensemble_valid": reg_metrics(valid_df["logS"].values, valid_df["camv"].values),
        "camv_ensemble_test": reg_metrics(test_df["logS"].values, test_df["camv"].values),
        "chemprop_test": reg_metrics(test_df["logS"].values, test_df["chemprop"].values),
        "blend_weight_chemprop": best_w,
        "blend_test": reg_metrics(test_df["logS"].values, blend_test),
        "blend_valid": reg_metrics(valid_df["logS"].values, blend_valid),
    }
    print(json.dumps(results, indent=2), flush=True)

    # --- benchmark v2 ---
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)].copy()
    bmean, bsd = predict_all(
        models, bench["smiles"].astype(str).tolist(), device, workers=args.workers,
        fp_map=load_fp_map("benchmark"),
    )
    bench["camv"] = bmean
    bench["camv_sd"] = bsd
    old = pd.read_csv(ROOT / "results/predictions/linker_payload_benchmark_v2_predictions.csv")
    bench = bench.merge(
        old[["name", "chemprop_logS", "xgboost_logS", "esol_logS", "clogp", "mw"]],
        on="name",
        how="left",
    )
    bench["blend"] = best_w * bench["chemprop_logS"] + (1 - best_w) * bench["camv"]
    bench.to_csv(ROOT / "results/predictions/camv_benchmark_v2_ensemble.csv", index=False)

    rows = []
    for task in TASKS:
        if task not in bench.columns:
            continue
        sub = bench[bench[task].notna()]
        for model, col in [
            ("camv_ensemble", "camv"),
            ("chemprop", "chemprop_logS"),
            ("blend", "blend"),
            ("clogp", "clogp"),
        ]:
            score = sub[col].values.astype(float)
            if model == "clogp":
                score = -score
            auc = roc_auc_score(sub[task].astype(int), score) if sub[task].nunique() == 2 else np.nan
            lo, hi = bootstrap_auc(sub[task].astype(int).values, score) if sub[task].nunique() == 2 else (np.nan, np.nan)
            pos, neg = score[sub[task].values == 1], score[sub[task].values == 0]
            pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
            rows.append(
                {
                    "task": task,
                    "model": model,
                    "auc": auc,
                    "auc_lo95": lo,
                    "auc_hi95": hi,
                    "pairwise": float(np.mean(pairs)) if pairs else np.nan,
                    "n_pairs": len(pairs),
                }
            )
    task_df = pd.DataFrame(rows)
    task_df.to_csv(ROOT / "results/metrics/camv_ensemble_benchmark_tasks.csv", index=False)

    # --- report ---
    lines = [
        "# CAMV ensemble and Chemprop blend",
        "",
        f"Checkpoints: {', '.join(args.checkpoints)}",
        "",
        "## AqSolDB",
        "",
        "| model | split | n | RMSE | MAE | R2 | Spearman |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for key, label, split in [
        ("camv_ensemble_test", "CAMV ensemble", "test"),
        ("chemprop_test", "Chemprop", "test"),
        ("blend_test", "Blend (w chosen on valid)", "test"),
        ("blend_valid", "Blend (w chosen on valid)", "valid"),
    ]:
        r = results[key]
        lines.append(
            f"| {label} | {split} | {r['n']} | {r['rmse']:.3f} | {r['mae']:.3f} | "
            f"{r['r2']:.3f} | {r['spearman']:.3f} |"
        )
    lines += [
        "",
        f"Blend weight on Chemprop (chosen on validation): **{best_w:.2f}**; "
        f"CAMV weight = {1 - best_w:.2f}.",
        "",
        "## Benchmark v2",
        "",
        "| task | model | AUC (95% CI) | pairwise | pairs |",
        "|---|---|---:|---:|---:|",
    ]
    order = {t: i for i, t in enumerate(TASKS)}
    task_df["_o"] = task_df["task"].map(order)
    for _, r in task_df.sort_values(["_o", "auc"], ascending=[True, False]).iterrows():
        lines.append(
            f"| {TASK_LABELS.get(r['task'], r['task'])} | {r['model']} | "
            f"{r['auc']:.3f} [{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | "
            f"{r['pairwise']:.3f} | {int(r['n_pairs'])} |"
        )
    lines += [
        "",
        "## Interpretation",
        "",
        "- The blend weight is selected on AqSolDB validation, not on the external benchmark.",
        "- If the optimal Chemprop weight is near 1.0, the external data do not support adding CAMV.",
        "- The benchmark is small; CIs are wide.",
    ]
    (ROOT / args.out_report).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Wrote", args.out_report, flush=True)


if __name__ == "__main__":
    main()
