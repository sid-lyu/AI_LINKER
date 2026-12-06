#!/usr/bin/env python3
"""Compare MOSAIC-Net multi-objective ranking with the consensus ranker."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
SETS = ["pilot", "expanded", "beam", "mini"]
SHORTLIST = ["PILOT-0026", "EXP-00615", "EXP-00608"]
REFERENCE = ["PILOT-0172"]


def main() -> None:
    lines = [
        "# MOSAIC-Net vs consensus（多目标排序 vs 共识排序）",
        "",
        "比较两条排序在候选库上的一致性；MOSAIC 的 `mosaic_rank` 来自 balanced（平衡）",
        "偏好权重 `[0.4, 0.2, 0.2, 0.2]`。",
        "",
        "| set | n | Spearman(consensus vs mosaic) | top-20 overlap | MOSAIC Pareto n |",
        "|---|---:|---:|---:|---:|",
    ]
    for name in SETS:
        cpath = ROOT / f"results/predictions/consensus_{name}.csv"
        mpath = ROOT / f"results/predictions/mosaic_{name}.csv"
        if not cpath.exists() or not mpath.exists():
            lines.append(f"| {name} | - | - | - | - |")
            continue
        c = pd.read_csv(cpath)
        m = pd.read_csv(mpath)
        keep = [k for k in ["ID", "consensus_rank", "consensus_rank_score"] if k in c.columns]
        df = c[keep].merge(
            m[[k for k in ["ID", "mosaic_rank", "preference_score", "pareto",
                           "mosaic_logS", "mosaic_release_score", "mosaic_stability",
                           "sa_true", "mosaic_sa", "architecture"] if k in m.columns]],
            on="ID", how="inner",
        )
        rho = spearmanr(df["consensus_rank"], df["mosaic_rank"]).statistic
        ctop = set(df.nsmallest(20, "consensus_rank")["ID"])
        mtop = set(df.nsmallest(20, "mosaic_rank")["ID"])
        lines.append(
            f"| {name} | {len(df)} | {rho:.3f} | {len(ctop & mtop)}/20 | "
            f"{int(df['pareto'].sum()) if 'pareto' in df else 0} |"
        )

    lines += [
        "",
        "## 重点候选在 MOSAIC 中的位置",
        "",
        "| ID | set | MOSAIC rank | consensus rank | Pareto | logS | release | stability | SAscore |",
        "|---|---|---:|---:|---|---:|---:|---:|---:|",
    ]
    for cid in SHORTLIST + REFERENCE:
        found = False
        for name in SETS:
            mpath = ROOT / f"results/predictions/mosaic_{name}.csv"
            cpath = ROOT / f"results/predictions/consensus_{name}.csv"
            if not mpath.exists():
                continue
            m = pd.read_csv(mpath)
            hit = m[m["ID"].astype(str) == cid]
            if hit.empty:
                continue
            r = hit.iloc[0]
            crank = "-"
            if cpath.exists():
                c = pd.read_csv(cpath)
                chit = c[c["ID"].astype(str) == cid]
                if not chit.empty:
                    crank = int(chit.iloc[0]["consensus_rank"]) if "consensus_rank" in c.columns else "-"
            lines.append(
                f"| {cid} | {name} | {int(r.get('mosaic_rank', -1))} | {crank} | "
                f"{r.get('pareto', '')} | {r.get('mosaic_logS', np.nan):.2f} | "
                f"{r.get('mosaic_release_score', np.nan):.2f} | "
                f"{r.get('mosaic_stability', np.nan):.2f} | "
                f"{r.get('sa_true', r.get('mosaic_sa', np.nan)):.2f} |"
            )
            found = True
            break
        if not found:
            lines.append(f"| {cid} | - | - | - | - | - | - | - | - |")

    lines += [
        "",
        "> 说明：consensus 只排 solubility（溶解度）；MOSAIC 的 balanced 排序同时考虑",
        "> release/stability/synthesis，因此两者不完全一致是预期的。重点看短名单是否仍在",
        "> MOSAIC 的高分区，以及是否出现“溶解度更高但 release 更慢”的取舍。",
    ]
    (ROOT / "reports/MOSAIC_CONSENSUS_COMPARISON.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    print("wrote reports/MOSAIC_CONSENSUS_COMPARISON.md")


if __name__ == "__main__":
    main()
