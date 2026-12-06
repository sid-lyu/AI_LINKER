#!/usr/bin/env python3
"""XGBoost on AqSolDB + CASR-1 only (more relevant data).

The full merged set includes Biogen (pH 6.8), ASAP (kinetic) and BigSolDB
(water/solvent conditions), which hurt the AqSolDB test. This experiment keeps
only AqSolDB + CASR-1 (drug-like, room-temperature aqueous) and asks whether
more *relevant* data helps.

Outputs:
    results/metrics/casr1_xgb_test_metrics.csv
    results/predictions/casr1_xgb_test_predictions.csv
    reports/casr1_xgb_retraining.md

Run:
    python scripts/27_train_casr1_xgb.py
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
    mask_tr = train["sources"].str.contains("AqSolDB|CASR1", regex=True)
    mask_va = valid["sources"].str.contains("AqSolDB|CASR1", regex=True)
    train = train[mask_tr].reset_index(drop=True)
    valid = valid[mask_va].reset_index(drop=True)
    print(f"train {len(train):,}; valid {len(valid):,}; test {len(test):,}")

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
        n_estimators=1200, learning_rate=0.03, max_depth=6,
        subsample=0.8, colsample_bytree=0.8, reg_lambda=1.0,
        random_state=42, n_jobs=-1, tree_method="hist",
        eval_metric="rmse", early_stopping_rounds=50,
    )
    model.fit(
        X_train, train["logS"].values,
        eval_set=[(X_valid, valid["logS"].values)], verbose=False,
    )
    pred = model.predict(X_test)
    m = metrics(test["logS"].values, pred)
    pred_df = test[["ID", "SMILES", "logS"]].copy()
    pred_df["pred"] = pred
    pred_df.to_csv(ROOT / "results/predictions/casr1_xgb_test_predictions.csv", index=False)
    pd.DataFrame([{"model": "xgb_aqsoldb_casr1", **m}]).to_csv(
        ROOT / "results/metrics/casr1_xgb_test_metrics.csv", index=False
    )

    lines = [
        "# XGBoost on AqSolDB + CASR-1 only",
        "",
        f"- Train: **{len(train):,}**; valid: **{len(valid):,}**; AqSolDB test: **{len(test):,}**.",
        "- Only AqSolDB + CASR-1 (drug-like, room-temperature aqueous); Biogen/ASAP/BigSolDB excluded.",
        "- Strict split: no AqSolDB test compound or test scaffold in train/valid.",
        "",
        "## Test metrics",
        "",
        "| model | n | RMSE | MAE | R² | Spearman |",
        "|---|---:|---:|---:|---:|---:|",
        "| XGBoost (AqSolDB-only, reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |",
        "| XGBoost (full merged, 19k) | 950 | 1.173 | 0.819 | 0.743 | 0.868 |",
        f"| **XGBoost (AqSolDB + CASR-1, 16.8k)** | {m['n']} | **{m['rmse']:.3f}** | **{m['mae']:.3f}** | **{m['r2']:.3f}** | **{m['spearman']:.3f}** |",
        "",
        "## Files",
        "",
        "- `results/metrics/casr1_xgb_test_metrics.csv`",
        "- `results/predictions/casr1_xgb_test_predictions.csv`",
    ]
    (ROOT / "reports/casr1_xgb_retraining.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"XGBoost AqSolDB+CASR1: RMSE {m['rmse']:.3f}, R2 {m['r2']:.3f}, Spearman {m['spearman']:.3f}")


if __name__ == "__main__":
    main()
