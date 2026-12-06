#!/usr/bin/env python3
"""Pre-registered new model family for the 94k stress test: Morgan + KRR.

See reports/STRESS_TEST_94K_PREREG.md. Fixed grid, selected on validation only.
Outputs:
    results/predictions/large_krr.csv
    results/metrics/krr_test_metrics.json
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import spearmanr
from sklearn.kernel_ridge import KernelRidge
from sklearn.metrics import mean_absolute_error, r2_score

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]
RADIUS = 2
NBITS = 2048
ALPHAS = [0.1, 1.0]
GAMMAS = [1e-4, 3e-4, 1e-3]


def fps(smiles) -> np.ndarray:
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)
    out = np.zeros((len(smiles), NBITS), dtype=np.float32)
    for i, s in enumerate(smiles):
        mol = Chem.MolFromSmiles(str(s))
        if mol is None:
            continue
        fp = gen.GetFingerprint(mol)
        DataStructs.ConvertToNumpyArray(fp, out[i])
    return out


def main() -> None:
    t0 = time.time()
    tr = pd.read_csv(ROOT / "data/processed/train.csv")
    va = pd.read_csv(ROOT / "data/processed/valid.csv")
    te = pd.read_csv(ROOT / "data/processed/test.csv")
    for d in (tr, va, te):
        d.dropna(subset=["SMILES", "logS"], inplace=True)

    Xtr, Xva, Xte = fps(tr.SMILES), fps(va.SMILES), fps(te.SMILES)
    ytr, yva, yte = tr.logS.values, va.logS.values, te.logS.values
    ymean = float(ytr.mean())

    best = None
    for a in ALPHAS:
        for g in GAMMAS:
            m = KernelRidge(kernel="rbf", alpha=a, gamma=g)
            m.fit(Xtr, ytr - ymean)
            p = m.predict(Xva) + ymean
            rmse = float(np.sqrt(np.mean((p - yva) ** 2)))
            print(f"alpha={a} gamma={g} valid RMSE={rmse:.4f}", flush=True)
            if best is None or rmse < best[0]:
                best = (rmse, a, g, m)
    _, alpha, gamma, model = best
    print(f"selected alpha={alpha} gamma={gamma}", flush=True)

    pte = model.predict(Xte) + ymean
    metrics = {
        "alpha": alpha, "gamma": gamma,
        "valid_rmse": best[0],
        "test_rmse": float(np.sqrt(np.mean((pte - yte) ** 2))),
        "test_mae": float(mean_absolute_error(yte, pte)),
        "test_r2": float(r2_score(yte, pte)),
        "test_spearman": float(spearmanr(yte, pte).statistic),
    }
    print(json.dumps(metrics, indent=2), flush=True)
    (ROOT / "results/metrics/krr_test_metrics.json").write_text(
        json.dumps(metrics, indent=2), encoding="utf-8"
    )

    large = pd.read_csv(ROOT / "data/processed/large_conjugates.csv", usecols=["ID", "SMILES"])
    preds = []
    chunk = 2000
    for start in range(0, len(large), chunk):
        sl = large.iloc[start:start + chunk]
        X = fps(sl.SMILES.astype(str).tolist())
        preds.append(model.predict(X) + ymean)
        if start % 20000 == 0:
            print(f"predicted {start + len(sl)}/{len(large)} ({time.time()-t0:.0f}s)", flush=True)
    large["krr_logS"] = np.concatenate(preds)
    large[["ID", "krr_logS"]].to_csv(ROOT / "results/predictions/large_krr.csv", index=False)
    print("wrote results/predictions/large_krr.csv", flush=True)


if __name__ == "__main__":
    main()
