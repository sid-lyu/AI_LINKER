#!/usr/bin/env python3
"""Score the 94k large library with the existing XGBoost descriptor model."""

from __future__ import annotations

import importlib.util
import time
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

spec = importlib.util.spec_from_file_location("desc", ROOT / "scripts/02_train_descriptor_baseline.py")
desc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(desc)
FEATURES = list(desc.DESCRIPTORS)

feat = pd.read_csv(ROOT / "data/processed/descriptor_features.csv")
train_mask = feat["split"] == "train"
medians = feat.loc[train_mask, FEATURES].median()
Xtrain = feat.loc[train_mask, FEATURES].fillna(medians).fillna(0.0).values.astype(np.float64)
lower = np.nanpercentile(Xtrain, 0.1, axis=0)
upper = np.nanpercentile(Xtrain, 99.9, axis=0)
model = joblib.load(ROOT / "models/descriptor_xgb.joblib")

large = pd.read_csv(ROOT / "data/processed/large_conjugates.csv", usecols=["ID", "SMILES"])
t0 = time.time()
rows = []
for start in range(0, len(large), 5000):
    chunk = large.iloc[start:start + 5000]
    feats = pd.DataFrame([desc.descriptor_row(s) for s in chunk.SMILES.astype(str)])
    X = (
        feats[FEATURES]
        .replace([np.inf, -np.inf], np.nan)
        .fillna(medians)
        .fillna(0.0)
        .values.astype(np.float64)
    )
    X = np.clip(X, lower, upper)
    rows.append(model.predict(X))
    print(f"{start + len(chunk)}/{len(large)} ({time.time()-t0:.0f}s)", flush=True)

large["xgb_logS"] = np.concatenate(rows)
large[["ID", "xgb_logS"]].to_csv(ROOT / "results/predictions/large_xgb.csv", index=False)
print("wrote results/predictions/large_xgb.csv", flush=True)
