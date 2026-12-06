#!/usr/bin/env python3
"""Evaluate MOSAIC-Net: solubility, release, stability, synthesis, Pareto ranking."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.metrics import (
    accuracy_score, f1_score, mean_absolute_error, r2_score, roc_auc_score,
)
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from mosaic_core import (  # noqa: E402
    MosaicGraph, MosaicNet, build_mosaic_graph, collate_mosaic,
    objective_matrix, pareto_front, preference_score,
)

TASKS = ["lp_water", "lp_all_binary", "combined_primary", "combined_sens_both"]


def load_model(path, device):
    ckpt = torch.load(ROOT / path, map_location="cpu", weights_only=False)
    cfg = ckpt["config"]
    model = MosaicNet(
        hidden=cfg["hidden"], layers=cfg["layers"],
        n_heads=4, n_transformer=cfg["n_transformer"], dropout=0.0,
    ).to(device)
    model.load_state_dict(ckpt["model"])
    model.eval()
    return model, ckpt


def to_graphs(smiles, rows=None, drop_chem=False):
    out = []
    for i, s in enumerate(smiles):
        row = rows[i] if rows is not None else None
        g = build_mosaic_graph(s, row)
        if g is not None:
            if drop_chem:
                g.chem = np.zeros_like(g.chem)
            out.append(g)
    return out


@torch.no_grad()
def predict(model, items, device, batch_size=64, workers=4):
    loader = DataLoader(
        items, batch_size=batch_size, shuffle=False,
        num_workers=workers, collate_fn=collate_mosaic, pin_memory=True,
    )
    sol, rel, stab, sa = [], [], [], []
    for batch in loader:
        batch = {k: v.to(device) if torch.is_tensor(v) else v for k, v in batch.items()}
        out = model(batch)
        sol.append(out["sol_mean"].cpu().numpy())
        rel.append(torch.softmax(out["release_logits"], -1).cpu().numpy())
        stab.append(torch.sigmoid(out["stability_logit"]).cpu().numpy())
        sa.append(out["sa_pred"].cpu().numpy() * 10.0)
    return (
        np.concatenate(sol), np.concatenate(rel),
        np.concatenate(stab), np.concatenate(sa),
    )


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
    ap.add_argument("--checkpoint", default="models/mosaic_seed0.pt")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--virtual-n", type=int, default=10000,
                    help="training virtual size, to rebuild and exclude the training pool")
    ap.add_argument("--train-seed", type=int, default=0)
    ap.add_argument("--skip-candidates", action="store_true")
    ap.add_argument("--tag", default="")
    ap.add_argument("--out-report", default="reports/MOSAIC_EVAL.md")
    args = ap.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model, ckpt = load_model(args.checkpoint, device)
    drop_chem = bool(ckpt.get("config", {}).get("drop_chem", False))
    print("loaded", args.checkpoint, "best_epoch", ckpt.get("best_epoch"),
          "drop_chem", drop_chem, flush=True)

    # ---------------- AqSolDB test ----------------
    test = pd.read_csv(ROOT / "data/processed/test.csv")
    test = test[test["SMILES"].notna()].reset_index(drop=True)
    items = to_graphs(test["SMILES"].astype(str).tolist(), drop_chem=drop_chem)
    sol, _, _, sa = predict(model, items, device, workers=args.workers)
    y = test["logS"].values[:len(sol)]
    test_metrics = {
        "n": int(len(y)),
        "rmse": float(np.sqrt(np.mean((y - sol) ** 2))),
        "mae": float(mean_absolute_error(y, sol)),
        "r2": float(r2_score(y, sol)),
        "spearman": float(spearmanr(y, sol).statistic),
    }

    # ---------------- benchmark v2 solubility ----------------
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[bench["smiles"].notna()].reset_index(drop=True)
    bitems = to_graphs(bench["smiles"].astype(str).tolist(), drop_chem=drop_chem)
    bsol, brel, bstab, bsa = predict(model, bitems, device, workers=args.workers)
    bench = bench.iloc[:len(bsol)].copy()
    bench["mosaic_logS"] = bsol
    bench["mosaic_release_fast"] = brel[:, 2]
    bench["mosaic_stability"] = bstab
    bench["mosaic_sa"] = bsa
    old = pd.read_csv(ROOT / "results/predictions/linker_payload_benchmark_v2_predictions.csv")
    bench = bench.merge(
        old[["name", "chemprop_logS", "xgboost_logS", "esol_logS", "clogp"]],
        on="name", how="left",
    )
    bench.to_csv(ROOT / f"results/predictions/mosaic_benchmark_v2{args.tag}.csv", index=False)

    task_rows = []
    for task in TASKS:
        if task not in bench.columns:
            continue
        sub = bench[bench[task].notna()]
        yt = sub[task].astype(int).values
        for name, col in [("mosaic", "mosaic_logS"), ("chemprop", "chemprop_logS"), ("clogp", "clogp")]:
            score = sub[col].values.astype(float)
            if name == "clogp":
                score = -score
            auc = roc_auc_score(yt, score) if len(set(yt)) == 2 else np.nan
            lo, hi = bootstrap_auc(yt, score) if len(set(yt)) == 2 else (np.nan, np.nan)
            pos, neg = score[yt == 1], score[yt == 0]
            pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
            task_rows.append({
                "task": task, "model": name, "auc": auc, "auc_lo95": lo,
                "auc_hi95": hi, "pairwise": float(np.mean(pairs)) if pairs else np.nan,
                "n_pairs": len(pairs),
            })
    task_df = pd.DataFrame(task_rows)
    task_df.to_csv(ROOT / f"results/metrics/mosaic_benchmark_tasks{args.tag}.csv", index=False)

    # ---------------- virtual hold-out: release/stability/SA ----------------
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "mosaic_train", ROOT / "scripts/51_train_mosaic.py"
    )
    mt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mt)
    all_v = pd.read_csv(ROOT / "data/processed/merged_large_conjugates.csv")
    train_pool = set(all_v.sample(n=args.virtual_n, random_state=args.train_seed).index)
    vir = mt.virtual_items(2000, 999, exclude=train_pool)
    vsol, vrel, vstab, vsa = predict(model, vir, device, workers=args.workers)
    rel_y = np.asarray([g.y_release for g in vir])
    stab_y = np.asarray([g.y_stability for g in vir])
    sa_y = np.asarray([g.y_sa for g in vir])
    rel_mask = np.isfinite(rel_y)
    stab_mask = np.isfinite(stab_y)
    sa_mask = np.isfinite(sa_y)
    rel_metrics = {
        "accuracy": float(accuracy_score(rel_y[rel_mask], vrel[rel_mask].argmax(1))),
        "macro_f1": float(f1_score(rel_y[rel_mask], vrel[rel_mask].argmax(1), average="macro")),
    }
    stab_metrics = {
        "accuracy": float(accuracy_score(stab_y[stab_mask], (vstab[stab_mask] > 0.5).astype(float))),
    }
    sa_metrics = {
        "rmse": float(np.sqrt(np.mean((sa_y[sa_mask] - vsa[sa_mask]) ** 2))),
        "mae": float(mean_absolute_error(sa_y[sa_mask], vsa[sa_mask])),
    }

    # ---------------- candidates + Pareto ----------------
    candidate_sets = {
        "pilot": "data/processed/pilot_conjugates.csv",
        "expanded": "data/processed/expanded_conjugates.csv",
        "beam": "results/metrics/beam_search_top100_with_xgb_esol.csv",
        "mini": "data/processed/mini_beam_conjugates.csv",
    }
    pareto_summary = {}
    for name, path in (candidate_sets.items() if not args.skip_candidates else []):
        df = pd.read_csv(ROOT / path)
        rows = []
        for _, r in df.iterrows():
            rows.append({
                "architecture": r.get("architecture"),
                "msa2_linkage": r.get("msa2_linkage"),
                "sn38_linkage": r.get("sn38_linkage"),
                "lactonization_risk": r.get("lactonization_risk"),
                "SAscore": r.get("SAscore"),
            })
        items = to_graphs(df["SMILES"].astype(str).tolist(), rows, drop_chem=drop_chem)
        if len(items) != len(df):
            print(f"WARNING {name}: {len(df) - len(items)} graphs failed to build", flush=True)
        csol, crel, cstab, csa = predict(model, items, device, workers=args.workers)
        n = min(len(df), len(csol))
        out = df.iloc[:n].copy()
        out["mosaic_logS"] = csol[:n]
        out["mosaic_release_fast"] = crel[:n, 2]
        out["mosaic_release_score"] = (crel[:n, 1] + 2 * crel[:n, 2]) / 2.0
        out["mosaic_stability"] = cstab[:n]
        out["mosaic_sa"] = csa[:n]
        # synthesis is a deterministic RDKit property: use the computed value for
        # ranking, and keep the model's SA head only as an evaluated surrogate.
        out["sa_true"] = np.asarray([g.y_sa for g in items[:n]], dtype=float)
        out["release_rule"] = [mt.release_class(a) for a in out["architecture"]]
        out["stability_rule"] = [
            mt.stability_label(x) for x in out.get("lactonization_risk", pd.Series([None] * n))
        ]
        rel_pred_cls = crel[:n].argmax(1)
        rel_mask = np.isfinite(out["release_rule"].values)
        stab_mask = np.isfinite(out["stability_rule"].values)
        rel_agree = float(
            np.mean(rel_pred_cls[rel_mask] == out["release_rule"].values[rel_mask])
        ) if rel_mask.any() else float("nan")
        stab_agree = float(
            np.mean(
                (out["mosaic_stability"].values[stab_mask] > 0.5)
                == (out["stability_rule"].values[stab_mask] == 1.0)
            )
        ) if stab_mask.any() else float("nan")
        sa_mae = float(np.nanmean(np.abs(out["mosaic_sa"].values - out["sa_true"].values)))
        obj = np.stack([out["mosaic_logS"].values, out["mosaic_release_score"].values,
                        out["mosaic_stability"].values, -out["sa_true"].values / 10.0], axis=1)
        out["pareto"] = pareto_front(obj)
        scenarios = {
            "solubility-first（溶解度优先）": [0.7, 0.1, 0.1, 0.1],
            "balanced（平衡）": [0.4, 0.2, 0.2, 0.2],
            "stability-first（稳定性优先）": [0.2, 0.2, 0.5, 0.1],
        }
        scenario_top = {}
        for sname, w in scenarios.items():
            out[f"pref_{sname}"] = preference_score(obj, w)
            cols = [c for c in ["ID", "architecture", "mosaic_logS",
                                 "mosaic_release_score", "mosaic_stability",
                                 "sa_true", "pareto", f"pref_{sname}"] if c in out.columns]
            scenario_top[sname] = out.nlargest(5, f"pref_{sname}")[cols].to_dict("records")
        out["preference_score"] = out["pref_balanced（平衡）"]
        out = out.sort_values("preference_score", ascending=False).reset_index(drop=True)
        out["mosaic_rank"] = np.arange(1, len(out) + 1)
        out.to_csv(ROOT / f"results/predictions/mosaic_{name}{args.tag}.csv", index=False)
        pareto_summary[name] = {
            "n": int(len(out)),
            "pareto_n": int(out["pareto"].sum()),
            "release_rule_agree": rel_agree,
            "stability_rule_agree": stab_agree,
            "sa_mae": sa_mae,
            "top10": out.head(10)[["ID", "architecture", "mosaic_logS",
                                   "mosaic_release_score", "mosaic_stability",
                                   "sa_true", "pareto", "preference_score"]].to_dict("records"),
            "topA": out[out["architecture"].astype(str).str.startswith("A_")].head(5)[
                ["ID", "architecture", "mosaic_logS", "mosaic_release_score",
                 "mosaic_stability", "sa_true", "pareto", "preference_score"]
            ].to_dict("records") if "architecture" in out.columns else [],
            "scenarios": scenario_top,
        }

    # ---------------- report ----------------
    lines = [
        "# MOSAIC-Net evaluation（多目标评估）",
        "",
        f"Checkpoint: `{args.checkpoint}`",
        f"- drop_chem（化学先验置零消融）: **{drop_chem}**",
        f"- virtual hold-out（虚拟留出集）: 2,000 个结构，与 {args.virtual_n} 个训练虚拟结构不相交",
        "",
        "## AqSolDB test（溶解度）",
        "",
        "| model | RMSE | MAE | R2 | Spearman |",
        "|---|---:|---:|---:|---:|",
        f"| MOSAIC-Net | {test_metrics['rmse']:.3f} | {test_metrics['mae']:.3f} | "
        f"{test_metrics['r2']:.3f} | {test_metrics['spearman']:.3f} |",
        "| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |",
        "",
        "## Benchmark v2（外部基准测试，溶解度头）",
        "",
        "| task | model | AUC (95% CI) | pairs |",
        "|---|---|---:|---:|",
    ]
    for _, r in task_df.sort_values(["task", "auc"], ascending=[True, False]).iterrows():
        lines.append(
            f"| {r['task']} | {r['model']} | {r['auc']:.3f} "
            f"[{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | {int(r['n_pairs'])} |"
        )
    lines += [
        "",
        "## Virtual hold-out（规则弱标签）",
        "",
        "| objective | metric | value |",
        "|---|---|---:|",
        f"| release（释放等级） | accuracy | {rel_metrics['accuracy']:.3f} |",
        f"| release（释放等级） | macro F1 | {rel_metrics['macro_f1']:.3f} |",
        f"| stability（稳定性） | accuracy | {stab_metrics['accuracy']:.3f} |",
        f"| synthesis（合成可及性） | RMSE | {sa_metrics['rmse']:.3f} |",
        f"| synthesis（合成可及性） | MAE | {sa_metrics['mae']:.3f} |",
        "",
        "> release/stability 是**规则弱标签**（ester 快、carbonate 中、carbamate 慢；MSA-2 酯有内酯化风险），",
        "> 不是实验动力学；这一节评估的是模型是否学到化学规则。",
        "",
        "## Pareto 候选（preference weights: 0.4 solubility, 0.2 release, 0.2 stability, 0.2 synthesis）",
        "",
        "> 排序中的 synthesis 轴使用 RDKit 精确计算的 SAscore（`sa_true`），不是模型预测值；",
        "> `mosaic_sa` 只作为模型代理精度评估。",
        "",
    ]
    for name, s in pareto_summary.items():
        lines.append(f"### {name}（n={s['n']}, Pareto={s['pareto_n']}）")
        lines.append("")
        lines.append(
            f"模型预测与规则的一致性：release **{s['release_rule_agree']:.3f}**、"
            f"stability **{s['stability_rule_agree']:.3f}**；SA 代理 MAE **{s['sa_mae']:.3f}**。"
        )
        lines.append("")
        lines.append("| rank | ID | architecture | logS | release_score | stability | SAscore(true) | Pareto |")
        lines.append("|---:|---|---|---:|---:|---:|---:|---|")
        for i, r in enumerate(s["top10"], 1):
            lines.append(
                f"| {i} | {r.get('ID')} | {r.get('architecture','')} | "
                f"{r.get('mosaic_logS', float('nan')):.2f} | "
                f"{r.get('mosaic_release_score', float('nan')):.2f} | "
                f"{r.get('mosaic_stability', float('nan')):.2f} | "
                f"{r.get('sa_true', float('nan')):.2f} | {r.get('pareto')} |"
            )
        lines.append("")
        for sname, recs in s["scenarios"].items():
            lines.append(f"**Preference: {sname}**")
            lines.append("")
            lines.append("| rank | ID | architecture | logS | release_score | stability | SAscore(true) |")
            lines.append("|---:|---|---|---:|---:|---:|---:|")
            for i, r in enumerate(recs, 1):
                lines.append(
                    f"| {i} | {r.get('ID')} | {r.get('architecture','')} | "
                    f"{r.get('mosaic_logS', float('nan')):.2f} | "
                    f"{r.get('mosaic_release_score', float('nan')):.2f} | "
                    f"{r.get('mosaic_stability', float('nan')):.2f} | "
                    f"{r.get('sa_true', float('nan')):.2f} |"
                )
            lines.append("")
    lines += [
        "## Interpretation",
        "",
        "- MOSAIC-Net outputs a 4-objective profile, not a single logS.",
        "- The Pareto front shows the solubility vs release/stability trade-off:",
        "  E (amide_carbamate) can be solubility-high but release-slow; A (amide_carbonate) is balanced.",
        "- release/stability heads distill rule-based chemistry priors; they are not experimental kinetics.",
        "- The solubility head is trained only on AqSolDB real labels; external benchmark is evaluation-only.",
        "- Candidate ranking uses computed SAscore on the synthesis axis because the SA head's error",
        "  is larger than the between-candidate spread; the SA head is reported as a surrogate only.",
    ]
    (ROOT / args.out_report).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"test": test_metrics, "release": rel_metrics,
                      "stability": stab_metrics, "synthesis": sa_metrics}, indent=2), flush=True)
    print("Wrote", args.out_report, flush=True)


if __name__ == "__main__":
    main()
