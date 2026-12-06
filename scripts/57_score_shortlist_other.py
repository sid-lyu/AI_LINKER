#!/usr/bin/env python3
"""Score the three shortlist molecules with XGBoost and the pre-registered KRR."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.kernel_ridge import KernelRidge

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]

# ---- XGBoost ----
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
xgb = joblib.load(ROOT / "models/descriptor_xgb.joblib")

sl = pd.read_csv(ROOT / "data/processed/stress_shortlist.csv")
f = pd.DataFrame([desc.descriptor_row(s) for s in sl.SMILES.astype(str)])
X = f[FEATURES].replace([np.inf, -np.inf], np.nan).fillna(medians).fillna(0.0).values.astype(np.float64)
sl["xgb_logS"] = xgb.predict(np.clip(X, lower, upper))
sl[["ID", "xgb_logS"]].to_csv(ROOT / "results/predictions/stress_shortlist_xgb.csv", index=False)

# ---- KRR ----
metrics = json.loads((ROOT / "results/metrics/krr_test_metrics.json").read_text())
tr = pd.read_csv(ROOT / "data/processed/train.csv").dropna(subset=["SMILES", "logS"])
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

def fps(smiles):
    out = np.zeros((len(smiles), 2048), dtype=np.float32)
    for i, s in enumerate(smiles):
        mol = Chem.MolFromSmiles(str(s))
        if mol is None:
            continue
        DataStructs.ConvertToNumpyArray(gen.GetFingerprint(mol), out[i])
    return out

ymean = float(tr.logS.mean())
model = KernelRidge(kernel="rbf", alpha=metrics["alpha"], gamma=metrics["gamma"])
model.fit(fps(tr.SMILES.astype(str).tolist()), tr.logS.values - ymean)
sl["krr_logS"] = model.predict(fps(sl.SMILES.astype(str).tolist())) + ymean
sl[["ID", "krr_logS"]].to_csv(ROOT / "results/predictions/stress_shortlist_krr.csv", index=False)
print(sl[["ID", "xgb_logS", "krr_logS"]].to_string(index=False))
