#!/usr/bin/env python3
"""Evaluate the fine-tuned MolFormer-XL on AqSolDB, benchmark v2, and candidates."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from transformers import AutoModelForSequenceClassification, AutoTokenizer

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / "models/molformer"
TASKS = ["lp_water", "lp_all_binary", "combined_primary", "combined_sens_both"]


@torch.no_grad()
def predict(model, tokenizer, smiles, device, batch_size=64, max_length=202):
    model.eval()
    preds = []
    for i in range(0, len(smiles), batch_size):
        batch = smiles[i:i + batch_size]
        enc = tokenizer(
            batch, return_tensors="pt", padding=True, truncation=True, max_length=max_length
        )
        enc = {k: v.to(device) for k, v in enc.items()}
        out = model(**enc).logits.squeeze(-1)
        preds.append(out.cpu().numpy())
    return np.concatenate(preds)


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
    ap.add_argument("--checkpoint", default="models/molformer_solubility.pt")
    ap.add_argument("--out-report", default="reports/molformer_eval.md")
    args = ap.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    tokenizer = AutoTokenizer.from_pretrained(str(MODEL_DIR), trust_remote_code=True)
    model = AutoModelForSequenceClassification.from_pretrained(
        str(MODEL_DIR), num_labels=1, trust_remote_code=True, ignore_mismatched_sizes=True
    ).to(device)
    ckpt = torch.load(ROOT / args.checkpoint, map_location="cpu", weights_only=False)
    model.load_state_dict(ckpt["model"])
    print("loaded", args.checkpoint, ckpt.get("test_metrics"), flush=True)

    test = pd.read_csv(ROOT / "data/processed/test.csv")
    test = test[test["SMILES"].notna()]
    pred = predict(model, tokenizer, test["SMILES"].astype(str).tolist(), device)
    from sklearn.metrics import mean_absolute_error, r2_score
    y = test["logS"].values
    test_metrics = {
        "rmse": float(np.sqrt(np.mean((y - pred) ** 2))),
        "mae": float(mean_absolute_error(y, pred)),
        "r2": float(r2_score(y, pred)),
        "spearman": float(spearmanr(y, pred).statistic),
    }

    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[bench["smiles"].notna()].copy()
    bench["molformer_logS"] = predict(model, tokenizer, bench["smiles"].astype(str).tolist(), device)
    old = pd.read_csv(ROOT / "results/predictions/linker_payload_benchmark_v2_predictions.csv")
    bench = bench.merge(
        old[["name", "chemprop_logS", "xgboost_logS", "esol_logS", "clogp", "mw"]],
        on="name", how="left",
    )
    bench.to_csv(ROOT / "results/predictions/molformer_benchmark_v2.csv", index=False)

    rows = []
    for task in TASKS:
        if task not in bench.columns:
            continue
        sub = bench[bench[task].notna()]
        yt = sub[task].astype(int).values
        for model_name, col in [
            ("molformer", "molformer_logS"),
            ("chemprop", "chemprop_logS"),
            ("clogp", "clogp"),
        ]:
            score = sub[col].values.astype(float)
            if model_name == "clogp":
                score = -score
            auc = roc_auc_score(yt, score) if len(set(yt)) == 2 else np.nan
            lo, hi = bootstrap_auc(yt, score) if len(set(yt)) == 2 else (np.nan, np.nan)
            pos, neg = score[yt == 1], score[yt == 0]
            pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
            rows.append({
                "task": task, "model": model_name, "auc": auc,
                "auc_lo95": lo, "auc_hi95": hi,
                "pairwise": float(np.mean(pairs)) if pairs else np.nan,
                "n_pairs": len(pairs),
            })
    task_df = pd.DataFrame(rows)
    task_df.to_csv(ROOT / "results/metrics/molformer_benchmark_tasks.csv", index=False)

    lines = [
        "# MolFormer-XL evaluation",
        "",
        f"Checkpoint: `{args.checkpoint}`",
        "",
        "## AqSolDB test",
        "",
        "| model | RMSE | MAE | R2 | Spearman |",
        "|---|---:|---:|---:|---:|",
        f"| MolFormer-XL | {test_metrics['rmse']:.3f} | {test_metrics['mae']:.3f} | "
        f"{test_metrics['r2']:.3f} | {test_metrics['spearman']:.3f} |",
        "| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |",
        "",
        "## Benchmark v2",
        "",
        "| task | model | AUC (95% CI) | pairs |",
        "|---|---|---:|---:|",
    ]
    for _, r in task_df.sort_values(["task", "auc"], ascending=[True, False]).iterrows():
        lines.append(
            f"| {r['task']} | {r['model']} | {r['auc']:.3f} "
            f"[{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | {int(r['n_pairs'])} |"
        )
    (ROOT / args.out_report).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(task_df.to_string(index=False))
    print("Wrote", args.out_report)


if __name__ == "__main__":
    main()
