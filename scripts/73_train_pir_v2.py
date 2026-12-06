#!/usr/bin/env python3
"""PIR prototype v2: valid splits (random / scaffold / leave-one-fast-architecture)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import xgboost as xgb
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import accuracy_score, f1_score
from sklearn.model_selection import GroupShuffleSplit, StratifiedShuffleSplit

ROOT = Path(__file__).resolve().parents[1]
RDLogger.DisableLog("rdApp.*")

RELEASE = {
    "A_amide_carbonate": 1, "B_ester_carbonate": 2, "C_amide_ester": 2,
    "D_ester_ester": 2, "E_amide_carbamate": 0, "F_ester_carbamate": 2,
}
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def morgan(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return np.zeros(2048, dtype=np.float32)
    out = np.zeros(2048, dtype=np.float32)
    DataStructs.ConvertToNumpyArray(GEN.GetFingerprint(m), out)
    return out


def mech(s, msa2, sn38):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    pats = [
        "[OX2][CX3](=[OX1])", "[NX3][CX3](=[OX1])",
        "[OX2][CX3](=[OX1])[OX2]", "[NX3][CX3](=[OX1])[OX2]",
        "[OX2H0]-[CH2]-[CH2]-[OX2H0]", "[OX2H]", "[NX3;H2,H1]",
        "[NX3;H2,H1][CX4][CX3](=[OX1])[OX2]",
        "[NX3;H2,H1][CX4][CX4][CX3](=[OX1])[OX2]",
        "[c][OX2][CX3](=[OX1])", "[OX2H][CX4][CX3](=[OX1])[OX2]",
    ]
    counts = [len(m.GetSubstructMatches(Chem.MolFromSmarts(p))) for p in pats]
    v = [
        float(msa2 == "amide"), float(msa2 == "ester"),
        float(sn38 == "carbonate"), float(sn38 == "ester"), float(sn38 == "carbamate"),
        *counts,
        Descriptors.MolWt(m), Crippen.MolLogP(m), rdMolDescriptors.CalcTPSA(m),
        rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
        rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcFractionCSP3(m),
        rdMolDescriptors.CalcNumAromaticRings(m),
    ]
    return np.asarray(v, dtype=np.float32)


def fit_eval(X, y, tr, te):
    params = {
        "objective": "multi:softprob", "num_class": 3, "max_depth": 6,
        "eta": 0.08, "subsample": 0.8, "colsample_bytree": 0.8,
        "nthread": 8, "eval_metric": "mlogloss",
    }
    dtrain = xgb.DMatrix(X[tr], label=y[tr]); dtest = xgb.DMatrix(X[te])
    bst = xgb.train(params, dtrain, num_boost_round=250)
    pred = bst.predict(dtest).argmax(1)
    return float(accuracy_score(y[te], pred)), float(f1_score(y[te], pred, average="macro")), int(len(te))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="reports/PIR_PROTOTYPE.md")
    args = ap.parse_args()
    d = pd.read_csv(ROOT / "data/processed/merged_large_conjugates.csv")
    d = d.sample(n=min(args.n, len(d)), random_state=args.seed).reset_index(drop=True)
    d["y"] = d.architecture.map(RELEASE)
    d = d[d.y.notna()].reset_index(drop=True)
    print("data", len(d), flush=True)
    Xm = np.stack([morgan(s) for s in d.SMILES])
    Xp = np.stack([mech(s, a, b) for s, a, b in zip(d.SMILES, d.msa2_linkage, d.sn38_linkage)])
    y = d.y.astype(int).values
    Xs = {"morgan": Xm, "mechanistic": Xp, "hybrid": np.concatenate([Xm, Xp], axis=1)}

    splits = {}
    # random stratified
    sss = StratifiedShuffleSplit(n_splits=1, test_size=0.2, random_state=0)
    tr, te = next(sss.split(Xm, y)); splits["random"] = (tr, te)
    # scaffold split, retry until all classes in train
    scaf = [MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(s)) for s in d.SMILES]
    groups = np.asarray(scaf)
    for seed in range(20):
        gss = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=seed)
        tr, te = next(gss.split(Xm, y, groups))
        if len(set(y[tr])) == 3 and len(set(y[te])) >= 2:
            splits["scaffold"] = (tr, te); break
    # leave-one-fast-architecture-out (B/C/D/F only; A medium, E slow stay in train)
    for arch in ["B_ester_carbonate", "C_amide_ester", "D_ester_ester", "F_ester_carbamate"]:
        te = np.where(d.architecture.values == arch)[0]
        tr = np.where(d.architecture.values != arch)[0]
        if len(set(y[tr])) == 3:
            splits[f"holdout_{arch.split('_')[0]}"] = (tr, te)

    rows = []
    for name, (tr, te) in splits.items():
        for fname, X in Xs.items():
            acc, f1, n = fit_eval(X, y, tr, te)
            rows.append({"split": name, "features": fname, "n_test": n,
                         "accuracy": acc, "macro_f1": f1})
            print(rows[-1], flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results/metrics/pir_splits.csv", index=False)
    lines = ["# PIR prototype v2: valid splits", "",
             "Release classes from architecture rules: 0 slow, 1 medium, 2 fast.", "",
             "| split | n | Morgan acc | Mechanistic acc | Hybrid acc | Morgan F1 | Mechanistic F1 | Hybrid F1 |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for s in df.split.unique():
        sub = df[df.split == s].set_index("features")
        lines.append(
            f"| {s} | {int(sub['n_test'].iloc[0])} | "
            f"{sub.loc['morgan','accuracy']:.3f} | {sub.loc['mechanistic','accuracy']:.3f} | {sub.loc['hybrid','accuracy']:.3f} | "
            f"{sub.loc['morgan','macro_f1']:.3f} | {sub.loc['mechanistic','macro_f1']:.3f} | {sub.loc['hybrid','macro_f1']:.3f} |"
        )
    lines += ["", "## Notes", "",
              "- `random`: stratified 80/20; all classes present.",
              "- `scaffold`: Murcko scaffold GroupShuffleSplit 80/20; tries seeds until all classes in train.",
              "- `holdout_B/C/D/F`: leave-one-fast-architecture-out; A (medium) and E (slow) remain in train.",
              "- A and E cannot be held out completely: their release class exists only in that architecture.",
              "- Labels are rule-based; high accuracy is rule reproduction, not experimental kinetics.",
              ""]
    (ROOT / args.out).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
