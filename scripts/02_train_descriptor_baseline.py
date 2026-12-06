#!/usr/bin/env python3
"""Train descriptor-based solubility baselines on the AqSolDB scaffold split.

Models:
    - Mean predictor (train mean)
    - RandomForest on RDKit 2D descriptors
    - XGBoost on RDKit 2D descriptors

Outputs:
    data/processed/descriptor_features.csv
    models/descriptor_rf.joblib
    models/descriptor_xgb.joblib
    results/metrics/descriptor_models_metrics.csv
    results/predictions/descriptor_models_predictions.csv
    results/feature_importance_descriptor.csv
    results/figures/descriptor_parity.png
    results/figures/descriptor_feature_importance.png
    reports/descriptor_model_report.md

Run:
    python scripts/02_train_descriptor_baseline.py
"""

from __future__ import annotations

import json
from pathlib import Path

import joblib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from xgboost import XGBRegressor

RDLogger.DisableLog("rdApp.*")

DESCRIPTORS = {
    "MolWt": Descriptors.MolWt,
    "MolLogP": Descriptors.MolLogP,
    "MolMR": Descriptors.MolMR,
    "TPSA": rdMolDescriptors.CalcTPSA,
    "HBD": rdMolDescriptors.CalcNumHBD,
    "HBA": rdMolDescriptors.CalcNumHBA,
    "RotBonds": rdMolDescriptors.CalcNumRotatableBonds,
    "Rings": rdMolDescriptors.CalcNumRings,
    "AromaticRings": rdMolDescriptors.CalcNumAromaticRings,
    "AliphaticRings": rdMolDescriptors.CalcNumAliphaticRings,
    "SaturatedRings": rdMolDescriptors.CalcNumSaturatedRings,
    "FractionCSP3": rdMolDescriptors.CalcFractionCSP3,
    "HeavyAtoms": Descriptors.HeavyAtomCount,
    "Heteroatoms": rdMolDescriptors.CalcNumHeteroatoms,
    "ValenceElectrons": Descriptors.NumValenceElectrons,
    "BalabanJ": Descriptors.BalabanJ,
    "BertzCT": Descriptors.BertzCT,
    "LabuteASA": rdMolDescriptors.CalcLabuteASA,
    "Chi0v": rdMolDescriptors.CalcChi0v,
    "Chi1v": rdMolDescriptors.CalcChi1v,
    "Kappa1": rdMolDescriptors.CalcKappa1,
    "Kappa2": rdMolDescriptors.CalcKappa2,
    "Kappa3": rdMolDescriptors.CalcKappa3,
    "HallKierAlpha": Descriptors.HallKierAlpha,
    "MaxPartialCharge": Descriptors.MaxPartialCharge,
    "MinPartialCharge": Descriptors.MinPartialCharge,
    "MaxAbsPartialCharge": Descriptors.MaxAbsPartialCharge,
    "MinAbsPartialCharge": Descriptors.MinAbsPartialCharge,
    "NHOHCount": Descriptors.NHOHCount,
    "NOCount": Descriptors.NOCount,
}


def descriptor_row(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {name: np.nan for name in DESCRIPTORS}
    out = {}
    for name, fn in DESCRIPTORS.items():
        try:
            val = float(fn(mol))
            out[name] = val if np.isfinite(val) else np.nan
        except Exception:
            out[name] = np.nan
    return out


def metrics(y_true, y_pred) -> dict:
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    if np.std(y_true) == 0 or np.std(y_pred) == 0:
        rho = np.nan
    else:
        rho = spearmanr(y_true, y_pred).correlation
    return {
        "n": int(len(y_true)),
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "r2": float(r2_score(y_true, y_pred)),
        "spearman": float(rho) if rho == rho else np.nan,
    }


def main() -> None:
    root = Path(".")
    train = pd.read_csv(root / "data/processed/train.csv")
    valid = pd.read_csv(root / "data/processed/valid.csv")
    test = pd.read_csv(root / "data/processed/test.csv")
    all_df = pd.concat([train, valid, test], ignore_index=True)

    feat_path = root / "data/processed/descriptor_features.csv"
    if feat_path.exists():
        feats = pd.read_csv(feat_path)
        if len(feats) != len(all_df):
            feats = None
    else:
        feats = None

    if feats is None:
        print("Computing RDKit descriptors...")
        feat_rows = [descriptor_row(s) for s in all_df["SMILES"].astype(str)]
        feats = pd.DataFrame(feat_rows)
        feat_table = pd.concat(
            [all_df[["ID", "SMILES", "split", "logS"]].reset_index(drop=True), feats],
            axis=1,
        )
        feat_table.to_csv(feat_path, index=False)
    else:
        print(f"Using cached descriptor features: {feat_path}")

    feature_cols = list(DESCRIPTORS)
    # Tree models handle NaN differently; fill with train medians for both.
    feats = feats.replace([np.inf, -np.inf], np.nan)
    train_mask = all_df["split"] == "train"
    medians = feats.loc[train_mask, feature_cols].median()
    X = (
        feats[feature_cols]
        .replace([np.inf, -np.inf], np.nan)
        .fillna(medians)
        .fillna(0.0)
        .values.astype(np.float64)
    )
    y = all_df["logS"].values

    splits = {}
    for name in ["train", "valid", "test"]:
        idx = np.where(all_df["split"].values == name)[0]
        splits[name] = idx

    # Clip extreme descriptor values to the train 0.1-99.9% range; some RDKit
    # descriptors can return inf or very large values for salts/odd structures.
    lower = np.nanpercentile(X[splits["train"]], 0.1, axis=0)
    upper = np.nanpercentile(X[splits["train"]], 99.9, axis=0)
    X = np.clip(X, lower, upper)

    X_train, y_train = X[splits["train"]], y[splits["train"]]
    X_valid, y_valid = X[splits["valid"]], y[splits["valid"]]
    X_test, y_test = X[splits["test"]], y[splits["test"]]

    results = []
    preds = []

    # Mean baseline
    mean_pred = np.full(len(y_train), float(y_train.mean()))
    for split_name, y_true in [("train", y_train), ("valid", y_valid), ("test", y_test)]:
        pred = np.full(len(y_true), float(y_train.mean()))
        m = metrics(y_true, pred)
        results.append({"model": "mean_baseline", "split": split_name, **m})
        preds.append(
            pd.DataFrame(
                {
                    "model": "mean_baseline",
                    "split": split_name,
                    "ID": all_df.loc[splits[split_name], "ID"].values,
                    "SMILES": all_df.loc[splits[split_name], "SMILES"].values,
                    "logS": y_true,
                    "pred": pred,
                }
            )
        )

    # RandomForest
    print("Training RandomForest...")
    rf = RandomForestRegressor(
        n_estimators=500,
        max_features="sqrt",
        min_samples_leaf=2,
        n_jobs=-1,
        random_state=42,
    )
    rf.fit(X_train, y_train)
    for split_name, Xs, y_true in [
        ("train", X_train, y_train),
        ("valid", X_valid, y_valid),
        ("test", X_test, y_test),
    ]:
        pred = rf.predict(Xs)
        m = metrics(y_true, pred)
        results.append({"model": "random_forest", "split": split_name, **m})
        preds.append(
            pd.DataFrame(
                {
                    "model": "random_forest",
                    "split": split_name,
                    "ID": all_df.loc[splits[split_name], "ID"].values,
                    "SMILES": all_df.loc[splits[split_name], "SMILES"].values,
                    "logS": y_true,
                    "pred": pred,
                }
            )
        )
    joblib.dump(rf, root / "models/descriptor_rf.joblib")

    # XGBoost
    print("Training XGBoost...")
    xgb = XGBRegressor(
        n_estimators=1000,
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
    try:
        xgb.fit(X_train, y_train, eval_set=[(X_valid, y_valid)], verbose=False)
    except TypeError:
        xgb = XGBRegressor(
            n_estimators=600,
            learning_rate=0.03,
            max_depth=6,
            subsample=0.8,
            colsample_bytree=0.8,
            reg_lambda=1.0,
            random_state=42,
            n_jobs=-1,
            tree_method="hist",
        )
        xgb.fit(X_train, y_train, verbose=False)
    for split_name, Xs, y_true in [
        ("train", X_train, y_train),
        ("valid", X_valid, y_valid),
        ("test", X_test, y_test),
    ]:
        pred = xgb.predict(Xs)
        m = metrics(y_true, pred)
        results.append({"model": "xgboost", "split": split_name, **m})
        preds.append(
            pd.DataFrame(
                {
                    "model": "xgboost",
                    "split": split_name,
                    "ID": all_df.loc[splits[split_name], "ID"].values,
                    "SMILES": all_df.loc[splits[split_name], "SMILES"].values,
                    "logS": y_true,
                    "pred": pred,
                }
            )
        )
    joblib.dump(xgb, root / "models/descriptor_xgb.joblib")

    metrics_df = pd.DataFrame(results)
    preds_df = pd.concat(preds, ignore_index=True)
    metrics_df.to_csv(root / "results/metrics/descriptor_models_metrics.csv", index=False)
    preds_df.to_csv(
        root / "results/predictions/descriptor_models_predictions.csv", index=False
    )

    # Feature importance
    imp = pd.DataFrame(
        {
            "feature": feature_cols,
            "random_forest": rf.feature_importances_,
            "xgboost": xgb.feature_importances_,
        }
    )
    imp["mean"] = imp[["random_forest", "xgboost"]].mean(axis=1)
    imp = imp.sort_values("mean", ascending=False)
    imp.to_csv(root / "results/feature_importance_descriptor.csv", index=False)

    # Parity plots
    fig, axes = plt.subplots(2, 2, figsize=(10, 9))
    for row, model_name in enumerate(["random_forest", "xgboost"]):
        for col, split_name in enumerate(["valid", "test"]):
            ax = axes[row, col]
            sub = preds_df[(preds_df.model == model_name) & (preds_df.split == split_name)]
            ax.scatter(sub["logS"], sub["pred"], s=12, alpha=0.5, edgecolors="none")
            lo = min(sub["logS"].min(), sub["pred"].min()) - 0.5
            hi = max(sub["logS"].max(), sub["pred"].max()) + 0.5
            ax.plot([lo, hi], [lo, hi], "k--", lw=1)
            m = metrics_df[
                (metrics_df.model == model_name) & (metrics_df.split == split_name)
            ].iloc[0]
            ax.set_title(f"{model_name} / {split_name}\nRMSE={m.rmse:.2f}, R²={m.r2:.2f}")
            ax.set_xlabel("Measured logS")
            ax.set_ylabel("Predicted logS")
            ax.set_xlim(lo, hi)
            ax.set_ylim(lo, hi)
    fig.tight_layout()
    fig.savefig(root / "results/figures/descriptor_parity.png", dpi=180)
    plt.close(fig)

    # Feature importance plot
    top = imp.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.barh(top["feature"], top["mean"], color="#4C78A8")
    ax.set_xlabel("Mean importance (RF / XGBoost)")
    ax.set_title("Top descriptor features")
    fig.tight_layout()
    fig.savefig(root / "results/figures/descriptor_feature_importance.png", dpi=180)
    plt.close(fig)

    # Report
    table = metrics_df.copy()
    for col in ["rmse", "mae", "r2", "spearman"]:
        table[col] = table[col].map(lambda x: f"{x:.3f}")
    lines = [
        "# Descriptor-based solubility baselines",
        "",
        "Target: AqSolDB `logS` (mol/L). Split: scaffold split from `01_curate_aqsoldb.py`.",
        "",
        "## Metrics",
        "",
        "| model | split | n | RMSE | MAE | R² | Spearman |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in table.iterrows():
        lines.append(
            f"| {r['model']} | {r['split']} | {r['n']} | {r['rmse']} | {r['mae']} | {r['r2']} | {r['spearman']} |"
        )
    lines += [
        "",
        "## Top features",
        "",
        "| feature | mean importance |",
        "|---|---:|",
    ]
    for _, r in imp.head(10).iterrows():
        lines.append(f"| {r['feature']} | {r['mean']:.4f} |")
    lines += [
        "",
        "## Notes",
        "",
        "- Models are trained on the full curated SMILES (including salts/mixtures).",
        "- Descriptor features are RDKit 2D descriptors; missing values are filled with train medians.",
        "- XGBoost uses the validation split for early stopping.",
        "- The test set is scaffold-disjoint; performance is a realistic estimate for new scaffolds.",
        "- These models are small-molecule baselines. MSA-2–SN38 conjugates are out-of-domain; use predictions for ranking and attach uncertainty.",
        "",
        "## Files",
        "",
        "- `models/descriptor_rf.joblib`, `models/descriptor_xgb.joblib`",
        "- `results/metrics/descriptor_models_metrics.csv`",
        "- `results/predictions/descriptor_models_predictions.csv`",
        "- `results/feature_importance_descriptor.csv`",
        "- `results/figures/descriptor_parity.png`",
        "- `results/figures/descriptor_feature_importance.png`",
    ]
    (root / "reports/descriptor_model_report.md").write_text("\n".join(lines), encoding="utf-8")

    print("\nMetrics:")
    print(metrics_df.to_string(index=False))
    print("\nSaved descriptor models and report.")


if __name__ == "__main__":
    main()
