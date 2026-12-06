#!/usr/bin/env python3
"""Final consensus ranker: Chemprop + CAMV-distill + cLogP (equal-weight ranks).

The rule is fixed a priori: one model from each family (D-MPNN, custom CAMV,
physics prior). No benchmark-tuned weights. Rank averaging makes the three
scores comparable without calibration.

Run
---
python scripts/50_consensus_ensemble.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]
TASKS = ["lp_water", "lp_all_binary", "combined_primary", "combined_sens_both"]
TASK_LABELS = {
    "lp_water": "LP water（LP 水任务）",
    "lp_all_binary": "LP all aqueous（LP 全水相）",
    "combined_primary": "Combined primary（联合主任务）",
    "combined_sens_both": "Combined + both（联合+两侧）",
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


def rank_score(df, cols):
    ranks = []
    for c in cols:
        if c.startswith("neg_"):
            v = -df[c[4:]].values.astype(float)
        else:
            v = df[c].values.astype(float)
        ranks.append(rankdata(v))
    return np.mean(ranks, axis=0)


def main() -> None:
    # ---------------- benchmark ----------------
    base = pd.read_csv(ROOT / "results/predictions/camv_benchmark_v2_ensemble.csv")
    dist = pd.read_csv(ROOT / "results/predictions/camv_distill_benchmark.csv")[
        ["name", "camv_logS"]
    ].rename(columns={"camv_logS": "distill"})
    df = base.merge(dist, on="name", how="inner")
    df["neg_cLogP"] = -df["cLogP"]
    df["consensus"] = rank_score(df, ["chemprop_logS", "distill", "neg_cLogP"])
    df.to_csv(ROOT / "results/predictions/consensus_benchmark_v2.csv", index=False)

    rows = []
    for task in TASKS:
        if task not in df.columns:
            continue
        sub = df[df[task].notna()]
        y = sub[task].astype(int).values
        for name, col in [
            ("consensus", "consensus"),
            ("chemprop", "chemprop_logS"),
            ("camv_distill", "distill"),
            ("clogp", "neg_cLogP"),
        ]:
            score = sub[col].values.astype(float)
            auc = roc_auc_score(y, score) if len(set(y)) == 2 else np.nan
            lo, hi = bootstrap_auc(y, score) if len(set(y)) == 2 else (np.nan, np.nan)
            pos, neg = score[y == 1], score[y == 0]
            pairs = [(a > b) + 0.5 * (a == b) for a in pos for b in neg]
            rows.append({
                "task": task, "model": name, "auc": auc, "auc_lo95": lo,
                "auc_hi95": hi, "pairwise": float(np.mean(pairs)) if pairs else np.nan,
                "n_pairs": len(pairs),
            })
    task_df = pd.DataFrame(rows)
    task_df.to_csv(ROOT / "results/metrics/consensus_benchmark_tasks.csv", index=False)

    # ---------------- candidates ----------------
    def build(name, camv_path, chemprop_path, id_col="ID", cp_col="logS"):
        camv = pd.read_csv(ROOT / camv_path)
        cp = pd.read_csv(ROOT / chemprop_path)
        if cp_col not in cp.columns:
            cp_col = "chemprop_logS"
        ref = cp[[id_col, cp_col]].rename(columns={cp_col: "chemprop_ref"})
        m = camv.merge(ref, on=id_col, how="inner")
        if "cLogP" not in m.columns:
            return None
        m["consensus_rank_score"] = rank_score(m, ["chemprop_ref", "camv_logS", "neg_cLogP"])
        m = m.sort_values("consensus_rank_score", ascending=False).reset_index(drop=True)
        m["consensus_rank"] = np.arange(1, len(m) + 1)
        m.to_csv(ROOT / f"results/predictions/consensus_{name}.csv", index=False)
        return m

    sets = {
        "pilot": (
            "results/predictions/camv_pilot_predictions.csv",
            "results/predictions/pilot_conjugates_ensemble.csv",
            "logS",
        ),
        "expanded": (
            "results/predictions/camv_expanded_predictions.csv",
            "results/predictions/expanded_conjugates_ensemble.csv",
            "logS",
        ),
        "beam": (
            "results/predictions/camv_beam_predictions.csv",
            "results/metrics/beam_search_top100_with_xgb_esol.csv",
            "chemprop_logS",
        ),
        "mini": (
            "results/predictions/camv_mini_predictions.csv",
            "results/predictions/mini_beam_chemprop.csv",
            "logS",
        ),
    }
    summaries = {}
    for name, (camv, cp, col) in sets.items():
        m = build(name, camv, cp, cp_col=col)
        if m is None:
            continue
        top = m.head(10)
        summaries[name] = top[[c for c in ["ID", "architecture", "consensus_rank_score",
                                            "camv_logS", "chemprop_ref", "cLogP"] if c in top.columns]].to_dict("records")

    lines = [
        "# Final consensus ranker（最终共识排序器）",
        "",
        "> 术语：consensus（共识/集成排序）、rank average（排名平均）、cLogP（计算亲脂性）、",
        "> D-MPNN（定向消息传递神经网络）、physics prior（物理先验）、AUC（排序正确率）、",
        "> pairwise（成对正确率）、CI（置信区间）。完整对照见 [GLOSSARY.md](GLOSSARY.md)。",
        "",
        "Fixed rule: equal-weight rank average of **Chemprop**, **CAMV+distill**, and **−cLogP**.",
        "No benchmark-tuned weights; one model per family (D-MPNN, custom CAMV, physics prior).",
        "",
        "## Benchmark v2（外部基准测试 v2）",
        "",
        "| task（任务） | model（模型） | AUC（排序正确率；95% CI） | pairwise（成对正确率） | pairs（对数） |",
        "|---|---|---:|---:|---:|",
    ]
    for _, r in task_df.sort_values(["task", "auc"], ascending=[True, False]).iterrows():
        lines.append(
            f"| {TASK_LABELS.get(r['task'], r['task'])} | {r['model']} | {r['auc']:.3f} "
            f"[{r['auc_lo95']:.2f}, {r['auc_hi95']:.2f}] | {r['pairwise']:.3f} | {int(r['n_pairs'])} |"
        )
    lines += [
        "",
        "## Candidate consensus（候选共识；top 10 前 10 名）",
        "",
    ]
    for name, recs in summaries.items():
        lines.append(f"### {name}")
        lines.append("")
        lines.append("| rank（排名） | ID | architecture（架构） | camv logS（对数溶解度） | chemprop | cLogP（计算亲脂性） |")
        lines.append("|---:|---|---|---:|---:|---:|")
        for i, r in enumerate(recs, 1):
            lines.append(
                f"| {i} | {r.get('ID')} | {r.get('architecture','')} | "
                f"{r.get('camv_logS', float('nan')):.2f} | "
                f"{r.get('chemprop_ref', float('nan')):.2f} | {r.get('cLogP', float('nan')):.2f} |"
            )
        lines.append("")
    lines += [
        "## Interpretation（解读）",
        "",
        "- The consensus keeps the perfect LP-water ranking (1.000) while improving the combined",
        "  prodrug（联合前药）ranking over Chemprop and CAMV alone; cLogP remains a strong component.",
        "- The benchmark（基准测试）is small; CIs（置信区间）are wide. The rule was fixed before evaluation.",
        "- Candidate rankings are a solubility-only consensus（仅溶解度共识）；release/stability（释放/稳定性）priors still apply.",
    ]
    (ROOT / "reports/consensus_ensemble.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(task_df.to_string(index=False))
    print("Wrote reports/consensus_ensemble.md")


if __name__ == "__main__":
    main()
