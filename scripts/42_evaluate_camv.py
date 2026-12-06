#!/usr/bin/env python3
"""Evaluate CAMV-Net checkpoints on AqSolDB, benchmark v2, and the project candidates.

Outputs
-------
results/metrics/camv_benchmark_v2_tasks.csv
results/metrics/camv_candidate_rankings.csv
results/predictions/camv_benchmark_v2_predictions.csv
results/predictions/camv_pilot_predictions.csv
results/predictions/camv_expanded_predictions.csv
results/predictions/camv_beam_predictions.csv
reports/camv_eval.md

Run
---
python scripts/42_evaluate_camv.py --checkpoint models/camv/full_ssl_seed0.pt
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
from sklearn.metrics import roc_auc_score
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


def load_model(path: str, device: torch.device):
    ckpt = torch.load(ROOT / path, map_location="cpu", weights_only=False)
    cfg = ckpt["config"]
    model = CAMVNet(
        hidden=cfg["hidden"],
        layers=cfg["layers"],
        dropout=0.0,
        use_frag=cfg["use_frag"],
        use_desc=cfg["use_desc"],
        use_fp=cfg.get("use_fp", False),
    ).to(device)
    model.load_state_dict(ckpt["model"])
    model.eval()
    return model, ckpt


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
def predict_smiles(model, smiles, ckpt, device, batch_size=64, workers=4, fp_map=None):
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
    means, logvars, logits = [], [], []
    for batch in loader:
        batch = {
            k: v.to(device) if torch.is_tensor(v) else v for k, v in batch.items()
        }
        out = model(batch)
        means.append(out["mean"].cpu().numpy())
        logvars.append(out["logvar"].cpu().numpy())
        logits.append(out["logit"].cpu().numpy())
    mean = np.concatenate(means) * ckpt["y_std"] + ckpt["y_mean"]
    logvar = np.concatenate(logvars)
    logit = np.concatenate(logits)
    return mean, logvar, logit


def bootstrap_auc(y, score, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    pos, neg = score[y == 1], score[y == 0]
    vals = np.empty(n_boot)
    for i in range(n_boot):
        ps = rng.choice(pos, len(pos), replace=True)
        ns = rng.choice(neg, len(neg), replace=True)
        vals[i] = np.mean((ps[:, None] > ns[None, :]) + 0.5 * (ps[:, None] == ns[None, :]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def task_metrics(df, task):
    sub = df[df[task].notna()].copy()
    y = sub[task].astype(int).values
    rows = []
    for model, col in [
        ("camv", "camv_logS"),
        ("chemprop", "chemprop_logS"),
        ("xgboost", "xgboost_logS"),
        ("esol", "esol_logS"),
        ("clogp", "clogp"),
        ("mw", "mw"),
    ]:
        if col not in sub.columns:
            continue
        score = sub[col].values.astype(float)
        if model in {"clogp", "mw"}:
            score = -score
        auc = roc_auc_score(y, score) if len(set(y)) == 2 else np.nan
        lo, hi = bootstrap_auc(y, score) if len(set(y)) == 2 else (np.nan, np.nan)
        pos = score[y == 1]
        neg = score[y == 0]
        pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
        rows.append(
            {
                "task": task,
                "model": model,
                "n_pos": int((y == 1).sum()),
                "n_neg": int((y == 0).sum()),
                "n_pairs": len(pairs),
                "auc": auc,
                "auc_lo95": lo,
                "auc_hi95": hi,
                "pairwise_accuracy": float(np.mean(pairs)) if pairs else np.nan,
            }
        )
    return pd.DataFrame(rows), sub


def regression_metrics(y_true, y_pred):
    from sklearn.metrics import mean_absolute_error, r2_score

    y_true, y_pred = np.asarray(y_true, float), np.asarray(y_pred, float)
    return {
        "n": int(len(y_true)),
        "rmse": float(np.sqrt(np.mean((y_true - y_pred) ** 2))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "r2": float(r2_score(y_true, y_pred)),
        "spearman": float(spearmanr(y_true, y_pred).statistic),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", default="models/camv/full_ssl_seed0.pt")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out-report", default="reports/camv_eval.md")
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model, ckpt = load_model(args.checkpoint, device)
    print(f"Loaded {args.checkpoint}: {ckpt['config']}", flush=True)

    # ---------------- AqSolDB test ----------------
    test_df = pd.read_csv(ROOT / "data/processed/test.csv")
    test_df = test_df[test_df["SMILES"].notna()].copy()
    test_pred, _, _ = predict_smiles(
        model,
        test_df["SMILES"].tolist(),
        ckpt,
        device,
        workers=args.workers,
        fp_map=load_fp_map("test"),
    )
    test_metrics = regression_metrics(test_df["logS"].values, test_pred)
    print("AqSolDB test:", test_metrics, flush=True)

    # ---------------- benchmark v2 ----------------
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)].copy()
    camv_mean, camv_logvar, camv_logit = predict_smiles(
        model,
        bench["smiles"].astype(str).tolist(),
        ckpt,
        device,
        workers=args.workers,
        fp_map=load_fp_map("benchmark"),
    )
    bench["camv_logS"] = camv_mean
    bench["camv_sd"] = np.sqrt(np.exp(camv_logvar))
    bench["camv_logit"] = camv_logit
    # Attach the existing Chemprop/XGBoost/ESOL/cLogP predictions by name.
    old = pd.read_csv(ROOT / "results/predictions/linker_payload_benchmark_v2_predictions.csv")
    keep = ["name", "chemprop_logS", "xgboost_logS", "esol_logS", "clogp", "tpsa", "mw"]
    bench = bench.merge(old[keep], on="name", how="left", suffixes=("", "_old"))
    bench.to_csv(
        ROOT / "results/predictions/camv_benchmark_v2_predictions.csv", index=False
    )

    task_frames = []
    for task in TASKS:
        if task in bench.columns:
            m, _ = task_metrics(bench, task)
            task_frames.append(m)
    tasks_df = pd.concat(task_frames, ignore_index=True)
    tasks_df.to_csv(ROOT / "results/metrics/camv_benchmark_v2_tasks.csv", index=False)

    # ---------------- candidate predictions ----------------
    candidates = {}
    for name, path in [
        ("pilot", "data/processed/pilot_conjugates.csv"),
        ("expanded", "data/processed/expanded_conjugates.csv"),
        ("beam", "results/metrics/beam_search_top100_with_xgb_esol.csv"),
        ("mini", "data/processed/mini_beam_conjugates.csv"),
    ]:
        p = ROOT / path
        if not p.exists():
            continue
        df = pd.read_csv(p)
        if "SMILES" not in df.columns:
            continue
        mean, logvar, logit = predict_smiles(
            model,
            df["SMILES"].astype(str).tolist(),
            ckpt,
            device,
            workers=args.workers,
            fp_map=load_fp_map(name),
        )
        df = df.copy()
        df["camv_logS"] = mean
        df["camv_var"] = np.exp(logvar)
        df["camv_sd"] = np.sqrt(df["camv_var"])
        df["camv_lcb"] = df["camv_logS"] - df["camv_sd"]
        df = df.sort_values("camv_lcb", ascending=False).reset_index(drop=True)
        df["camv_rank"] = np.arange(1, len(df) + 1)
        df.to_csv(ROOT / f"results/predictions/camv_{name}_predictions.csv", index=False)
        candidates[name] = df
        print(f"{name}: {len(df)} candidates predicted", flush=True)

    # Merge the pilot/expanded/beam comparison with the existing Chemprop predictions.
    rank_rows = []
    for name, df in candidates.items():
        cp_path = {
            "pilot": "results/predictions/pilot_conjugates_ensemble.csv",
            "expanded": "results/predictions/expanded_conjugates_ensemble.csv",
            "beam": "results/metrics/beam_search_top100_with_xgb_esol.csv",
            "mini": "results/predictions/mini_beam_chemprop.csv",
        }.get(name)
        if not cp_path or not (ROOT / cp_path).exists():
            continue
        cp = pd.read_csv(ROOT / cp_path)
        cp_col = "chemprop_logS" if "chemprop_logS" in cp.columns else "logS"
        if "ID" not in cp.columns or cp_col not in cp.columns:
            continue
        ref = cp[["ID", cp_col]].rename(columns={cp_col: "chemprop_ref"})
        merged = df.merge(ref, on="ID", how="inner")
        if len(merged) < 3:
            continue
        rho = spearmanr(merged["camv_logS"], merged["chemprop_ref"]).statistic
        k = min(50, len(merged))
        top_camv = set(merged.nlargest(k, "camv_lcb")["ID"])
        top_cp = set(merged.nlargest(k, "chemprop_ref")["ID"])
        rank_rows.append(
            {
                "library": name,
                "n": len(merged),
                "spearman_camv_vs_chemprop": float(rho),
                f"top{k}_overlap": len(top_camv & top_cp) / k,
            }
        )
    rank_df = pd.DataFrame(rank_rows)
    rank_df.to_csv(ROOT / "results/metrics/camv_candidate_rankings.csv", index=False)

    # ---------------- ablation table ----------------
    ablations = []
    for p in sorted((ROOT / "results/metrics").glob("camv_*.json")):
        if "_smoke" in p.stem:
            continue
        try:
            js = json.loads(p.read_text())
        except Exception:
            continue
        if "test" not in js:
            continue
        ablations.append(
            {
                "run": p.stem.replace("camv_", ""),
                "variant": js.get("variant"),
                "pretrained": bool(js.get("pretrained")),
                "seed": js.get("seed"),
                "best_epoch": js.get("best_epoch"),
                **{f"test_{k}": v for k, v in js["test"].items()},
            }
        )
    ablation_df = pd.DataFrame(ablations)
    ablation_df.to_csv(ROOT / "results/metrics/camv_ablation_summary.csv", index=False)

    # ---------------- report ----------------
    lines = [
        "# CAMV-Net evaluation",
        "",
        f"Checkpoint: `{args.checkpoint}`",
        "",
        "## AqSolDB test (n=950, scaffold-disjoint)",
        "",
        "| model | RMSE | MAE | R2 | Spearman |",
        "|---|---:|---:|---:|---:|",
        f"| CAMV-Net | {test_metrics['rmse']:.3f} | {test_metrics['mae']:.3f} | "
        f"{test_metrics['r2']:.3f} | {test_metrics['spearman']:.3f} |",
        "| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |",
        "| XGBoost 30 descriptors (reference) | 1.090 | 0.776 | 0.778 | 0.893 |",
        "| Consensus 0.5 Chemprop + 0.5 XGBoost (reference) | 0.977 | 0.693 | 0.822 | 0.915 |",
        "",
        "## Benchmark v2 tasks",
        "",
        "| task | model | AUC (95% CI) | pairs |",
        "|---|---|---:|---:|",
    ]
    order = {t: i for i, t in enumerate(TASKS)}
    tasks_df["_o"] = tasks_df["task"].map(order)
    for _, r in tasks_df.sort_values(["_o", "auc"], ascending=[True, False]).iterrows():
        lines.append(
            f"| {TASK_LABELS.get(r['task'], r['task'])} | {r['model']} | "
            f"{r['auc']:.3f} [{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | {int(r['n_pairs'])} |"
        )

    lines += [
        "",
        "## Candidate rank agreement",
        "",
        "| library | n | Spearman CAMV vs Chemprop | top-50 overlap |",
        "|---|---:|---:|---:|",
    ]
    for _, r in rank_df.iterrows():
        lines.append(
            f"| {r['library']} | {int(r['n'])} | {r['spearman_camv_vs_chemprop']:.3f} | "
            f"{r['top50_overlap']:.3f} |"
        )

    lines += [
        "",
        "## Ablations",
        "",
        "| run | variant | pretrained | best epoch | test RMSE | test R2 | test Spearman |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for _, r in ablation_df.sort_values("test_rmse").iterrows():
        lines.append(
            f"| {r['run']} | {r['variant']} | {r['pretrained']} | {int(r['best_epoch'])} | "
            f"{r['test_rmse']:.3f} | {r['test_r2']:.3f} | {r['test_spearman']:.3f} |"
        )

    lines += [
        "",
        "## Interpretation",
        "",
        "- CAMV-Net is a custom fragment-aware multi-view model, not a wrapper around Chemprop.",
        "- The AqSolDB test is in-domain; the benchmark v2 is the out-of-domain test.",
        "- Candidate rank agreement with Chemprop is a sanity check, not a correctness proof.",
        "- All benchmark numbers are small-n and should be read with the bootstrap CIs.",
    ]
    (ROOT / args.out_report).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Wrote", args.out_report, flush=True)


if __name__ == "__main__":
    main()
