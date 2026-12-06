#!/usr/bin/env python3
"""Negative-aware solubility modelling with literature hard negatives.

Motivation
----------
A regression model trained on AqSolDB sees mostly small molecules. The
literature benchmark contains large linker-payloads with known soluble /
insoluble outcomes. This script asks three questions:

1. Does an explicit binary classifier (soluble vs insoluble) separate the
   literature positives/negatives better than the regression score?
2. Does adding the literature hard negatives to training help (leave-one-out)?
3. Does adding more public negative samples (merged low-logS compounds) help?

Outputs
-------
results/metrics/negative_aware_metrics.csv
results/metrics/negative_aware_loo.csv
results/predictions/negative_aware_benchmark_predictions.csv
reports/negative_aware_solubility.md

Run
---
python scripts/34_negative_aware_solubility.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import RDLogger
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    roc_auc_score,
)
from xgboost import XGBClassifier

ROOT = Path(__file__).resolve().parents[1]
RDLogger.DisableLog("rdApp.*")

spec = importlib.util.spec_from_file_location(
    "desc_baseline", ROOT / "scripts/02_train_descriptor_baseline.py"
)
_desc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_desc)
DESCRIPTORS = _desc.DESCRIPTORS
descriptor_row = _desc.descriptor_row

SOLUBLE_CUT = -3.0
INSOLUBLE_CUT = -5.0


def load_aqsoldb():
    frames = []
    for split in ["train", "valid", "test"]:
        df = pd.read_csv(ROOT / f"data/processed/{split}.csv")
        df["split"] = split
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def make_xy(df: pd.DataFrame, feats: pd.DataFrame, medians, lower, upper):
    X = feats[list(DESCRIPTORS)].replace([np.inf, -np.inf], np.nan)
    X = X.fillna(medians).fillna(0.0).values
    X = np.clip(X, lower, upper)
    y = np.where(df["logS"] >= SOLUBLE_CUT, 1, np.where(df["logS"] <= INSOLUBLE_CUT, 0, -1))
    return X, y


def fit_classifier(X, y, Xv=None, yv=None):
    clf = XGBClassifier(
        n_estimators=1000,
        learning_rate=0.03,
        max_depth=6,
        subsample=0.8,
        colsample_bytree=0.8,
        reg_lambda=1.0,
        random_state=42,
        n_jobs=-1,
        tree_method="hist",
        eval_metric="logloss",
        early_stopping_rounds=50,
    )
    if Xv is not None:
        clf.fit(X, y, eval_set=[(Xv, yv)], verbose=False)
    else:
        clf = XGBClassifier(
            n_estimators=600, learning_rate=0.03, max_depth=6,
            subsample=0.8, colsample_bytree=0.8, reg_lambda=1.0,
            random_state=42, n_jobs=-1, tree_method="hist",
        )
        clf.fit(X, y, verbose=False)
    return clf


def pairwise_acc(labels, scores):
    sol = scores[labels == 1]
    ins = scores[labels == 0]
    vals = [(a > b) + 0.5 * (a == b) for a in sol for b in ins]
    return float(np.mean(vals)) if vals else np.nan


def main() -> None:
    aq = load_aqsoldb()
    feats_all = pd.read_csv(ROOT / "data/processed/descriptor_features.csv")
    feats_all = feats_all.replace([np.inf, -np.inf], np.nan)
    feature_cols = list(DESCRIPTORS)
    train_mask = aq["split"] == "train"
    medians = feats_all.loc[train_mask, feature_cols].median()
    lower = np.nanpercentile(feats_all.loc[train_mask, feature_cols].fillna(medians).values, 0.1, axis=0)
    upper = np.nanpercentile(feats_all.loc[train_mask, feature_cols].fillna(medians).values, 99.9, axis=0)

    X_all, y_all = make_xy(aq, feats_all, medians, lower, upper)
    tr = aq["split"].values == "train"
    va = aq["split"].values == "valid"
    te = aq["split"].values == "test"
    keep_tr = y_all != -1
    keep_va = y_all != -1
    keep_te = y_all != -1
    Xtr, ytr = X_all[tr & keep_tr], y_all[tr & keep_tr]
    Xva, yva = X_all[va & keep_va], y_all[va & keep_va]
    Xte, yte = X_all[te & keep_te], y_all[te & keep_te]
    print(f"AqSolDB binary: train {len(ytr)} (pos {ytr.sum()}), valid {len(yva)}, test {len(yte)} (pos {yte.sum()})")

    clf = fit_classifier(Xtr, ytr, Xva, yva)
    proba_test = clf.predict_proba(Xte)[:, 1]
    pred_test = (proba_test >= 0.5).astype(int)
    aq_metrics = {
        "auc": roc_auc_score(yte, proba_test),
        "accuracy": accuracy_score(yte, pred_test),
        "balanced_accuracy": balanced_accuracy_score(yte, pred_test),
        "positives": int(yte.sum()),
        "negatives": int((yte == 0).sum()),
    }
    print("AqSolDB test:", aq_metrics)

    # Literature benchmark
    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark.csv")
    bench = bench[
        bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)
        & bench["label"].isin(["soluble", "insoluble"])
    ].copy()
    bench["y"] = (bench["label"] == "soluble").astype(int)
    bench_feats = pd.DataFrame([descriptor_row(s) for s in bench["smiles"]])
    Xb = bench_feats[feature_cols].replace([np.inf, -np.inf], np.nan).fillna(medians).fillna(0.0).values
    Xb = np.clip(Xb, lower, upper)
    bench["clf_proba"] = clf.predict_proba(Xb)[:, 1]
    bench["clf_pred"] = (bench["clf_proba"] >= 0.5).astype(int)
    bench["reg_logS"] = joblib.load(ROOT / "models/descriptor_xgb.joblib").predict(Xb)
    bench_auc = roc_auc_score(bench["y"], bench["clf_proba"])
    bench_pair = pairwise_acc(bench["y"].values, bench["clf_proba"].values)
    reg_auc = roc_auc_score(bench["y"], bench["reg_logS"])
    reg_pair = pairwise_acc(bench["y"].values, bench["reg_logS"].values)
    print(f"Literature benchmark: clf AUC {bench_auc:.3f}, pair {bench_pair:.3f}; reg AUC {reg_auc:.3f}, pair {reg_pair:.3f}")

    # LOO augmentation with literature rows at different weights.
    loo_rows = []
    for weight in [1, 5, 20, 50, 100]:
        preds = []
        for i in range(len(bench)):
            mask = np.ones(len(bench), dtype=bool)
            mask[i] = False
            X_aug = np.vstack([Xtr, Xb[mask]])
            y_aug = np.concatenate([ytr, bench["y"].values[mask]])
            w_aug = np.concatenate([np.ones(len(ytr)), np.full(mask.sum(), weight)])
            clf_i = XGBClassifier(
                n_estimators=400, learning_rate=0.03, max_depth=6,
                subsample=0.8, colsample_bytree=0.8, reg_lambda=1.0,
                random_state=42, n_jobs=-1, tree_method="hist",
            )
            clf_i.fit(X_aug, y_aug, sample_weight=w_aug, verbose=False)
            preds.append(clf_i.predict_proba(Xb[i : i + 1])[0, 1])
        preds = np.array(preds)
        loo_rows.append({
            "weight": weight,
            "loo_auc": roc_auc_score(bench["y"], preds),
            "loo_pairwise": pairwise_acc(bench["y"].values, preds),
            "loo_accuracy": accuracy_score(bench["y"], (preds >= 0.5).astype(int)),
        })
    loo = pd.DataFrame(loo_rows)
    print(loo.to_string(index=False))

    # Merged public negatives (add low-logS compounds not already in AqSolDB).
    merged = pd.read_csv(ROOT / "data/processed/merged_train_strict.csv")
    aq_smiles = set(aq["SMILES"].astype(str))
    merged_neg = merged[(merged["logS"] <= INSOLUBLE_CUT) & (~merged["SMILES"].astype(str).isin(aq_smiles))]
    print(f"Merged extra negatives: {len(merged_neg)}")
    merged_metrics = {}
    if len(merged_neg):
        mf = pd.DataFrame([descriptor_row(s) for s in merged_neg["SMILES"].astype(str)])
        Xm = mf[feature_cols].replace([np.inf, -np.inf], np.nan).fillna(medians).fillna(0.0).values
        Xm = np.clip(Xm, lower, upper)
        X_aug = np.vstack([Xtr, Xm])
        y_aug = np.concatenate([ytr, np.zeros(len(Xm), dtype=int)])
        clf_m = fit_classifier(X_aug, y_aug, Xva, yva)
        p_m = clf_m.predict_proba(Xte)[:, 1]
        b_m = clf_m.predict_proba(Xb)[:, 1]
        merged_metrics = {
            "aq_auc": roc_auc_score(yte, p_m),
            "aq_accuracy": accuracy_score(yte, (p_m >= 0.5).astype(int)),
            "bench_auc": roc_auc_score(bench["y"], b_m),
            "bench_pairwise": pairwise_acc(bench["y"].values, b_m),
        }
        print("Merged negatives:", merged_metrics)

    metrics = pd.DataFrame([
        {"model": "aqsoldb_classifier", "dataset": "AqSolDB_test", **aq_metrics},
        {"model": "aqsoldb_classifier", "dataset": "lit_benchmark",
         "auc": bench_auc, "accuracy": accuracy_score(bench["y"], bench["clf_pred"]),
         "balanced_accuracy": np.nan, "pairwise": bench_pair,
         "positives": int(bench["y"].sum()), "negatives": int((bench["y"] == 0).sum())},
        {"model": "aqsoldb_regression", "dataset": "lit_benchmark",
         "auc": reg_auc, "accuracy": np.nan, "balanced_accuracy": np.nan,
         "pairwise": reg_pair, "positives": int(bench["y"].sum()),
         "negatives": int((bench["y"] == 0).sum())},
    ])
    if merged_metrics:
        metrics = pd.concat([metrics, pd.DataFrame([{
            "model": "merged_negatives_classifier", "dataset": "AqSolDB_test",
            "auc": merged_metrics["aq_auc"], "accuracy": merged_metrics["aq_accuracy"],
            "balanced_accuracy": np.nan, "pairwise": np.nan,
            "positives": int(yte.sum()), "negatives": int((yte == 0).sum()),
        }, {
            "model": "merged_negatives_classifier", "dataset": "lit_benchmark",
            "auc": merged_metrics["bench_auc"], "accuracy": np.nan,
            "balanced_accuracy": np.nan, "pairwise": merged_metrics["bench_pairwise"],
            "positives": int(bench["y"].sum()), "negatives": int((bench["y"] == 0).sum()),
        }])], ignore_index=True)
    metrics.to_csv(ROOT / "results/metrics/negative_aware_metrics.csv", index=False)
    loo.to_csv(ROOT / "results/metrics/negative_aware_loo.csv", index=False)
    bench.to_csv(ROOT / "results/predictions/negative_aware_benchmark_predictions.csv", index=False)

    lines = [
        "# Negative-aware solubility modelling",
        "",
        "## Setup",
        "",
        f"- Binary labels from AqSolDB: soluble logS >= {SOLUBLE_CUT}; insoluble logS <= {INSOLUBLE_CUT}; ambiguous dropped.",
        f"- AqSolDB binary train {len(ytr)}, valid {len(yva)}, test {len(yte)}.",
        "- Literature benchmark: 4 soluble + 4 insoluble linker-payloads (conditional/relative excluded).",
        "",
        "## Results",
        "",
        "| model | dataset | AUC | accuracy | pairwise |",
        "|---|---|---:|---:|---:|",
    ]
    for _, r in metrics.iterrows():
        lines.append(
            f"| {r['model']} | {r['dataset']} | {r['auc']:.3f} | "
            f"{r['accuracy'] if pd.notna(r['accuracy']) else float('nan'):.3f} | "
            f"{r['pairwise'] if pd.notna(r['pairwise']) else float('nan'):.3f} |"
        )
    lines += [
        "",
        "## Leave-one-out literature augmentation",
        "",
        "Train on AqSolDB + the other 7 literature compounds, predict the held-out one. "
        "`weight` multiplies the literature rows.",
        "",
        "| weight | LOO AUC | LOO pairwise | LOO accuracy |",
        "|---:|---:|---:|---:|",
    ]
    for _, r in loo.iterrows():
        lines.append(f"| {r['weight']} | {r['loo_auc']:.3f} | {r['loo_pairwise']:.3f} | {r['loo_accuracy']:.3f} |")
    lines += [
        "",
        "## Interpretation",
        "",
        "- If the classifier AUC on the literature benchmark is high, an explicit soluble/insoluble head captures the prior better than regression.",
        "- If LOO AUC rises with weight, literature hard negatives add signal; if it falls, the rows are too few/too biased.",
        "- Merged public negatives are a stress test: more low-logS small molecules may or may not transfer to linker-payloads.",
        "- The literature benchmark is tiny (n=8); these are directional results, not final estimates.",
        "",
        "## Files",
        "",
        "- `results/metrics/negative_aware_metrics.csv`",
        "- `results/metrics/negative_aware_loo.csv`",
        "- `results/predictions/negative_aware_benchmark_predictions.csv`",
    ]
    (ROOT / "reports/negative_aware_solubility.md").write_text("\n".join(lines), encoding="utf-8")
    print("Wrote reports/negative_aware_solubility.md")


if __name__ == "__main__":
    main()
