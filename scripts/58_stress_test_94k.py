#!/usr/bin/env python3
"""Pre-registered 94k stress test report (see STRESS_TEST_94K_PREREG.md)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = ["PILOT-0026", "EXP-00615", "EXP-00608"]
MODELS = [("Chemprop", "chemprop_logS"), ("XGBoost", "xgb_logS"), ("KRR", "krr_logS")]
MSA2 = {"amide": 0.3, "ester": 0.7}
SN38 = {"carbonate": 0.9, "ester": 0.6, "carbamate": 0.4}


def add_release(df: pd.DataFrame) -> pd.DataFrame:
    df["release_score"] = (
        0.5 * df["msa2_linkage"].map(MSA2) + 0.5 * df["sn38_linkage"].map(SN38)
    )
    return df


def filter_mask(df: pd.DataFrame) -> pd.Series:
    return (
        (df["msa2_linkage"] == "amide")
        & (df["release_score"] >= 0.50)
        & (df["synth_score"] >= 0.40)
        & (df["MW"] <= 1050)
        & (df["cLogP"] <= 7.5)
        & (df["TPSA"] >= 170)
        & (df["HBD"] <= 6)
        & (df["HBA"] <= 22)
        & (df["RotBonds"] <= 30)
    )


def rank_pct(pool: np.ndarray, score: float) -> tuple[int, float]:
    rank = int((pool > score).sum() + 1)
    return rank, 100.0 * rank / len(pool)


def canon(s: str) -> str:
    mol = Chem.MolFromSmiles(str(s))
    return Chem.MolToSmiles(mol) if mol is not None else ""


def main() -> None:
    large = pd.read_csv(ROOT / "data/processed/large_conjugates.csv")
    cpred = pd.read_csv(ROOT / "results/predictions/large_conjugates_chemprop.csv")
    cpred = cpred.rename(columns={"logS": "chemprop_logS", "logS_unc": "chemprop_var"})
    xpred = pd.read_csv(ROOT / "results/predictions/large_xgb.csv")
    kpred = pd.read_csv(ROOT / "results/predictions/large_krr.csv")
    df = (
        large.merge(cpred[["ID", "chemprop_logS", "chemprop_var"]], on="ID", how="left")
        .merge(xpred, on="ID", how="left")
        .merge(kpred, on="ID", how="left")
    )
    df = add_release(df)
    df["chemprop_std"] = np.sqrt(df["chemprop_var"].clip(lower=0))

    sl = pd.read_csv(ROOT / "data/processed/stress_shortlist.csv")
    sc = pd.read_csv(ROOT / "results/predictions/stress_shortlist_chemprop.csv")
    sc = sc.rename(columns={"logS": "chemprop_logS", "logS_unc": "chemprop_var"})
    sx = pd.read_csv(ROOT / "results/predictions/stress_shortlist_xgb.csv")
    sk = pd.read_csv(ROOT / "results/predictions/stress_shortlist_krr.csv")
    short = sl.merge(sc[["ID", "chemprop_logS", "chemprop_var"]], on="ID").merge(sx, on="ID").merge(sk, on="ID")
    short["chemprop_std"] = np.sqrt(short["chemprop_var"].clip(lower=0))

    metrics = __import__("json").loads((ROOT / "results/metrics/krr_test_metrics.json").read_text())

    lines = [
        "# 94k stress test（9.4 万大库压力测试）",
        "",
        "Protocol: [STRESS_TEST_94K_PREREG.md](STRESS_TEST_94K_PREREG.md) — written before scoring.",
        "",
        f"KRR (pre-registered new model): alpha={metrics['alpha']}, gamma={metrics['gamma']}; "
        f"test RMSE **{metrics['test_rmse']:.3f}**, MAE {metrics['test_mae']:.3f}, "
        f"R² {metrics['test_r2']:.3f}, Spearman {metrics['test_spearman']:.3f}.",
        "",
    ]

    verdict_data = {}
    for pool_name, mask in [("filtered（同原筛选）", filter_mask(df)), ("all（不过滤）", pd.Series(True, index=df.index))]:
        pool = df[mask].copy()
        n = len(pool)
        pool_smiles = set(pool["SMILES"].map(canon))
        lines += [f"## Pool: {pool_name} — n={n:,}", ""]
        for model_name, col in MODELS:
            pool[col] = pool[col].astype(float)
        # equal-weight rank-average percentile for pool members
        pool["rank_avg"] = np.mean(
            [pool[col].rank(ascending=False, method="average").values / n for _, col in MODELS], axis=0
        )
        lines += [
            "| candidate | pool member | Chemprop top% | XGBoost top% | KRR top% | rank-average top% | Chemprop ±1σ band |",
            "|---|---|---:|---:|---:|---:|---:|",
        ]
        for cid in CANDIDATES:
            row = short[short.ID == cid].iloc[0]
            sl_smi = sl[sl.ID == cid].iloc[0]["SMILES"]
            member = canon(sl_smi) in pool_smiles
            cells = [cid, "yes" if member else "**no (score rank)**"]
            pcts = []
            for _, col in MODELS:
                rank, pct = rank_pct(pool[col].values, float(row[col]))
                pcts.append(pct)
                cells.append(f"{pct:.2f}%")
            avg_pct = float(np.mean(pcts))
            cells.append(f"**{avg_pct:.2f}%**")
            lo = rank_pct(pool["chemprop_logS"].values, float(row["chemprop_logS"] - row["chemprop_std"]))[1]
            hi = rank_pct(pool["chemprop_logS"].values, float(row["chemprop_logS"] + row["chemprop_std"]))[1]
            cells.append(f"{hi:.2f}–{lo:.2f}%")
            lines.append("| " + " | ".join(cells) + " |")
            if pool_name.startswith("filtered"):
                verdict_data[cid] = {"pcts": pcts, "avg": avg_pct}
        lines.append("")
        # score values table
        lines += [
            "| candidate | Chemprop logS | XGBoost logS | KRR logS |",
            "|---|---:|---:|---:|",
        ]
        for cid in CANDIDATES:
            r = short[short.ID == cid].iloc[0]
            lines.append(f"| {cid} | {r['chemprop_logS']:.2f} | {r['xgb_logS']:.2f} | {r['krr_logS']:.2f} |")
        lines.append("")

    # Pre-registered verdict (filtered pool).
    support = all(v["avg"] <= 5.0 for v in verdict_data.values())
    contradiction = any(
        sum(p > 10.0 for p in v["pcts"]) >= 2 for v in verdict_data.values()
    )
    if support:
        verdict = "**Support（支持）**: all three rank-average percentiles are within the top 5%."
    elif contradiction:
        verdict = "**Contradiction（不支持）**: at least one candidate is outside the top 10% under a majority of models."
    else:
        verdict = "**Mixed（混合）**: results differ by model; the pre-registered support criterion is not met, but the contradiction criterion is not met either."
    lines += ["## Pre-registered verdict", "", verdict, ""]

    lines += [
        "## Interpretation",
        "",
        "- `top%` = rank / pool size; lower is better. A pooled molecule with top% 1.0% is in the top 1% of the pool.",
        "- EXP-00608 is **not a member** of the 94,783 library; its numbers are the rank its predicted score would have",
        "  (score rank), not an actual member rank. This was fixed in the pre-registration.",
        "- Membership is checked by **canonical SMILES**, not by ID: the large library uses `LARGE-*` IDs.",
        "- **Verdict is driven by two things:** (i) KRR, the only new model family, puts all three at top ~40%",
        "  and is much weaker (test RMSE 1.545 vs 1.006); (ii) EXP-00608 is at 10.35% under Chemprop, just outside",
        "  the top 10%. PILOT-0026 and EXP-00615 are top 1.8–2.3% under Chemprop and top 5.2–5.3% under XGBoost.",
        "- The pre-registered support criterion (rank-average top 5%) is **not met**; the equal-weight average is",
        "  pulled to ~16–17% by KRR. No weight or model was changed after seeing this.",
        "- Per candidate under the pre-registered rule: PILOT-0026 and EXP-00615 fail only under KRR (mixed);",
        "  EXP-00608 is outside the top 10% under Chemprop (10.35%) and KRR (39.55%), i.e. majority — this is",
        "  what triggers the overall **contradiction** verdict.",
        "- The architecture filter does much of the work: without it, Chemprop puts PILOT-0026/EXP-00615 at ~17%",
        "  because E/C architectures flood the top. The trio's standing is A-filter-dependent, not model-universal.",
        "- The ±1σ band shifts the Chemprop score by one ensemble standard deviation; it is a sensitivity band, not a CI.",
        "- **Independence caveat:** Chemprop (primary, weight 0.70) and XGBoost (weight 0.25) were part of the original",
        "  selection. Only KRR is a genuinely new family; it is also much weaker (test RMSE 1.545 vs 1.006).",
        "  Therefore this is a stress test of competition size and one weak independent view, not an independent validation.",
        "- No model, weight, filter or pool was changed after seeing these numbers.",
        "",
    ]
    (ROOT / "reports/STRESS_TEST_94K.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote reports/STRESS_TEST_94K.md")


if __name__ == "__main__":
    main()
