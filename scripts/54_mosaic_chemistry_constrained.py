#!/usr/bin/env python3
"""Chemistry-constrained sensitivity ranking for MOSAIC candidates.

The MOSAIC stability head was trained on a label that only captures MSA-2
lactonization risk; it does not penalize hydrolysis of an aryl ester at the
SN38 10-OH.  This script recomputes the balanced ranking with SN38 esters
forced to unstable (a literature-motivated chemistry constraint) and reports
how the candidate ordering changes.  No model is retrained.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
import sys

sys.path.insert(0, str(ROOT / "scripts"))
from mosaic_core import preference_score  # noqa: E402

SETS = ["pilot", "expanded", "beam", "mini"]
KEY = ["PILOT-0026", "EXP-00615", "EXP-00608", "PILOT-0172"]


def main() -> None:
    lines = [
        "# MOSAIC-Net chemistry-constrained ranking（化学约束排序）",
        "",
        "主排序的 stability（稳定性）头只学过 MSA-2 内酯化风险，**没有惩罚 SN38 10-OH 芳基酯水解**。",
        "本敏感性分析把 `sn38_linkage == ester` 的候选稳定性置 0，再按同样的 balanced（平衡）",
        "权重 `[0.4, 0.2, 0.2, 0.2]` 重新排序；模型不重新训练。",
        "",
        "| set | n | 排名相关(Spearman) | 主排序 C/D 前 10 | 约束后 C/D 前 10 |",
        "|---|---:|---:|---:|---:|",
    ]
    frames = {}
    for name in SETS:
        path = ROOT / f"results/predictions/mosaic_{name}.csv"
        if not path.exists():
            continue
        m = pd.read_csv(path)
        if "sa_true" not in m.columns:
            m["sa_true"] = m["mosaic_sa"]
        if "release_rule" in m.columns:
            m["release_rule_score"] = m["release_rule"].astype(float) / 2.0
        else:
            m["release_rule_score"] = float("nan")
        ester = m["sn38_linkage"].astype(str).str.lower().eq("ester").values
        stab = m["mosaic_stability"].values.astype(float).copy()
        stab[ester] = 0.0
        obj = np.stack([
            m["mosaic_logS"].values.astype(float),
            m["mosaic_release_score"].values.astype(float),
            stab,
            -m["sa_true"].values.astype(float) / 10.0,
        ], axis=1)
        pref = preference_score(obj, [0.4, 0.2, 0.2, 0.2])
        m["stability_chem"] = stab
        m["preference_chem"] = pref
        order = np.argsort(-pref)
        rank_chem = np.empty(len(m), dtype=int)
        rank_chem[order] = np.arange(1, len(m) + 1)
        m["rank_chem"] = rank_chem
        frames[name] = m
        rho = pd.Series(m["mosaic_rank"]).corr(pd.Series(rank_chem), method="spearman")
        cd_main = (m.nsmallest(10, "mosaic_rank")["architecture"].astype(str)
                   .str.startswith(("C_", "D_"))).sum()
        cd_chem = (m.nsmallest(10, "rank_chem")["architecture"].astype(str)
                   .str.startswith(("C_", "D_"))).sum()
        lines.append(f"| {name} | {len(m)} | {rho:.3f} | {cd_main} | {cd_chem} |")

    for name in ("pilot", "expanded"):
        if name not in frames:
            continue
        m = frames[name]
        lines += [
            "",
            f"## {name}: balanced（平衡）化学约束后 top 10",
            "",
            "| rank | ID | architecture | logS | release(model) | release(rule) | stability(chem) | SAscore |",
            "|---:|---|---|---:|---:|---:|---:|---:|",
        ]
        for _, r in m.nsmallest(10, "rank_chem").iterrows():
            lines.append(
                f"| {int(r['rank_chem'])} | {r['ID']} | {r.get('architecture','')} | "
                f"{r['mosaic_logS']:.2f} | {r['mosaic_release_score']:.2f} | "
                f"{r['release_rule_score']:.2f} | {r['stability_chem']:.2f} | "
                f"{r['sa_true']:.2f} |"
            )

    lines += [
        "",
        "## 重点候选的位置变化",
        "",
        "| ID | set | 主排序 rank | 化学约束 rank | 变化 |",
        "|---|---|---:|---:|---:|",
    ]
    for cid in KEY:
        for name, m in frames.items():
            hit = m[m["ID"].astype(str) == cid]
            if hit.empty:
                continue
            r = hit.iloc[0]
            lines.append(
                f"| {cid} | {name} | {int(r['mosaic_rank'])} | {int(r['rank_chem'])} | "
                f"{int(r['mosaic_rank']) - int(r['rank_chem']):+d} |"
            )
            break

    lines += [
        "",
        "## 解释",
        "",
        "- 主排序把 C（amide_ester）排在前面，是因为现有 stability 标签只惩罚 MSA-2 内酯化，",
        "  SN38 芳基酯被当成稳定；这属于 **objective specification gap（目标定义缺口）**，不是模型 bug。",
        "- 加上文献支持的“SN38 酯不稳定”约束后，C/D 被压下去，A（amide_carbonate）回到前列；",
        "  PILOT-0026 / EXP-00615 / EXP-00608 的排序位置用于和项目 shortlist 对照。",
        "- 这是一项敏感性分析，不是新的实验证据；它说明多目标模型输出取决于目标定义。",
        "- 注意 PILOT-0164（E_amide_carbamate）：模型 release 预测 0.50，但规则应为 0.00（carbamate 慢）；",
        "  这是候选库 OOD 结构上的模型误差。排序时应同时看 release(rule) 列，不能只看总一致率。",
    ]
    (ROOT / "reports/MOSAIC_CHEM_CONSTRAINED.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    print("wrote reports/MOSAIC_CHEM_CONSTRAINED.md")


if __name__ == "__main__":
    main()
