#!/usr/bin/env python3
"""XGBoost on merged data with AqSolDB-priority labels.

The merged dataset uses the median logS across sources. For AqSolDB compounds,
that can differ from the original AqSolDB label and adds label noise. This
experiment keeps the same train/valid rows but uses the original AqSolDB logS
when available; external-only compounds keep the merged label.

This isolates label quality from data volume/composition.

Outputs:
    results/metrics/merged_xgb_aqpriority_metrics.csv
    results/predictions/merged_xgb_aqpriority_predictions.csv
    reports/merged_xgb_aqpriority.md

Run:
    python scripts/26_train_merged_xgb_aqpriority.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from xgboost import XGBRegressor

from importlib.util import module_from_spec, spec_from_file_location

ROOT = Path(__file__).resolve().parents[1]
_spec = spec_from_file_location("desc", ROOT / "scripts/02_train_descriptor_baseline.py")
_desc = module_from_spec(_spec)
_spec.loader.exec_module(_desc)
DESCRIPTORS = list(_desc.DESCRIPTORS)
descriptor_row = _desc.descriptor_row


def metrics(y, p):
    return {
        "n": len(y),
        "rmse": float(np.sqrt(mean_squared_error(y, p))),
        "mae": float(mean_absolute_error(y, p)),
        "r2": float(r2_score(y, p)),
        "spearman": float(spearmanr(y, p).correlation),
    }


def main() -> None:
    train = pd.read_csv(ROOT / "data/processed/merged_train_strict.csv")
    valid = pd.read_csv(ROOT / "data/processed/merged_valid_strict.csv")
    test = pd.read_csv(ROOT / "data/processed/aqsoldb_test.csv")
    aq = pd.read_csv(ROOT / "data/processed/aqsoldb_clean.csv")[["InChIKey", "logS"]]
    aq_map = aq.set_index("InChIKey")["logS"]

    # The strict split files do not carry InChIKey; attach it from merged.
    merged = pd.read_csv(ROOT / "data/processed/merged_solubility.csv")[["ID", "InChIKey"]]
    train = train.merge(merged, on="ID", how="left")
    valid = valid.merge(merged, on="ID", how="left")

    def priority_labels(frame: pd.DataFrame) -> pd.Series:
        mapped = frame["InChIKey"].map(aq_map)
        return mapped.fillna(frame["logS"])

    train["logS_priority"] = priority_labels(train)
    valid["logS_priority"] = priority_labels(valid)
    n_priority = train["logS_priority"].notna().sum()
    print(f"train {len(train):,}; AqSolDB-priority labels available: {n_priority:,}")

    feat_train = pd.DataFrame([descriptor_row(s) for s in train["SMILES"].astype(str)]).replace(
        [np.inf, -np.inf], np.nan
    )
    medians = feat_train[DESCRIPTORS].median()
    lower = np.nanpercentile(feat_train[DESCRIPTORS].values, 0.1, axis=0)
    upper = np.nanpercentile(feat_train[DESCRIPTORS].values, 99.9, axis=0)
    X_train = np.clip(
        feat_train[DESCRIPTORS].fillna(medians).fillna(0.0).values.astype(np.float64),
        lower,
        upper,
    )

    feat_valid = pd.DataFrame([descriptor_row(s) for s in valid["SMILES"].astype(str)]).replace(
        [np.inf, -np.inf], np.nan
    )
    X_valid = np.clip(
        feat_valid[DESCRIPTORS].fillna(medians).fillna(0.0).values.astype(np.float64),
        lower,
        upper,
    )
    feat_test = pd.DataFrame([descriptor_row(s) for s in test["SMILES"].astype(str)]).replace(
        [np.inf, -np.inf], np.nan
    )
    X_test = np.clip(
        feat_test[DESCRIPTORS].fillna(medians).fillna(0.0).values.astype(np.float64),
        lower,
        upper,
    )

    model = XGBRegressor(
        n_estimators=1200,
        learning_rate=0.03,
        max_depth=6,
        subsample=0.8,
        colsample_bytree=0.8,
        reg_lambda=1.0,
        random_state=42,
        n_jobs=-1,
        tree_method="hist",
        eval_metric="rmse",
        early_stopping_rounds=50,
    )
    model.fit(
        X_train,
        train["logS_priority"].values,
        eval_set=[(X_valid, valid["logS_priority"].values)],
        verbose=False,
    )
    pred = model.predict(X_test)
    m = metrics(test["logS"].values, pred)

    pred_df = test[["ID", "SMILES", "logS"]].copy()
    pred_df["pred"] = pred
    pred_df.to_csv(ROOT / "results/predictions/merged_xgb_aqpriority_predictions.csv", index=False)
    pd.DataFrame([{"model": "xgb_merged_aqpriority", **m}]).to_csv(
        ROOT / "results/metrics/merged_xgb_aqpriority_metrics.csv", index=False
    )

    lines = [
        "# XGBoost on merged data with AqSolDB-priority labels",
        "",
        f"- Train: **{len(train):,}**; valid: **{len(valid):,}**; AqSolDB test: **{len(test):,}**.",
        "- Same rows as the merged-strict experiment; AqSolDB compounds use the original AqSolDB logS.",
        "- External-only compounds keep the merged logS.",
        "",
        "## Test metrics",
        "",
        "| model | n | RMSE | MAE | R² | Spearman |",
        "|---|---:|---:|---:|---:|---:|",
        "| XGBoost (AqSolDB-only, reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |",
        "| XGBoost (merged median labels) | 950 | 1.173 | 0.819 | 0.743 | 0.868 |",
        f"| **XGBoost (merged, AqSolDB-priority labels)** | {m['n']} | **{m['rmse']:.3f}** | **{m['mae']:.3f}** | **{m['r2']:.3f}** | **{m['spearman']:.3f}** |",
        "",
        "## Files",
        "",
        "- `results/metrics/merged_xgb_aqpriority_metrics.csv`",
        "- `results/predictions/merged_xgb_aqpriority_predictions.csv`",
    ]
    (ROOT / "reports/merged_xgb_aqpriority.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"XGBoost merged + AqSolDB-priority: RMSE {m['rmse']:.3f}, R2 {m['r2']:.3f}, Spearman {m['spearman']:.3f}")


if __name__ == "__main__":
    main()
