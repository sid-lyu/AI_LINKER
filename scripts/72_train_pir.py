#!/usr/bin/env python3
"""PIR prototype: physics-informed release model with mechanistic features.

Leave-one-architecture-out evaluation of release-class prediction.
Compares Morgan-only, mechanistic-only, and hybrid features.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem import rdFingerprintGenerator
from sklearn.metrics import accuracy_score, f1_score
import xgboost as xgb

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
    fp = GEN.GetFingerprint(m)
    out = np.zeros(2048, dtype=np.float32)
    DataStructs.ConvertToNumpyArray(fp, out)
    return out


def mech(s, msa2, sn38):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    v = [
        float(msa2 == "amide"), float(msa2 == "ester"),
        float(sn38 == "carbonate"), float(sn38 == "ester"), float(sn38 == "carbamate"),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CX3](=[OX1])"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX3](=[OX1])"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CX3](=[OX1])[OX2]"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX3](=[OX1])[OX2]"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[OX2H0]-[CH2]-[CH2]-[OX2H0]"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[OX2H]"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[NX3;H2,H1]"))),
        Descriptors.MolWt(m), Crippen.MolLogP(m), rdMolDescriptors.CalcTPSA(m),
        rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
        rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcFractionCSP3(m),
        rdMolDescriptors.CalcNumAromaticRings(m),
        # neighboring-group flags
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[NX3;H2,H1][CX4][CX3](=[OX1])[OX2]"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[NX3;H2,H1][CX4][CX4][CX3](=[OX1])[OX2]"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[c][OX2][CX3](=[OX1])"))),
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[OX2H][CX4][CX3](=[OX1])[OX2]"))),
    ]
    return np.asarray(v, dtype=np.float32)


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
    Xm = np.stack([morgan(s) for s in d.SMILES])
    Xp = np.stack([mech(s, a, b) for s, a, b in zip(d.SMILES, d.msa2_linkage, d.sn38_linkage)])
    y = d.y.astype(int).values
    print("data", len(d), "features", Xm.shape, Xp.shape, flush=True)

    sets = {
        "morgan": Xm,
        "mechanistic": Xp,
        "hybrid": np.concatenate([Xm, Xp], axis=1),
    }
    rows = []
    for arch in sorted(d.architecture.unique()):
        tr = d.architecture.values != arch
        te = ~tr
        for name, X in sets.items():
            dtrain = xgb.DMatrix(X[tr], label=y[tr])
            dtest = xgb.DMatrix(X[te])
            params = {
                "objective": "multi:softprob", "num_class": 3,
                "max_depth": 6, "eta": 0.08, "subsample": 0.8,
                "colsample_bytree": 0.8, "nthread": 8, "eval_metric": "mlogloss",
            }
            bst = xgb.train(params, dtrain, num_boost_round=250)
            pred = bst.predict(dtest).argmax(1)
            rows.append({
                "heldout": arch, "features": name,
                "n": int(te.sum()),
                "accuracy": float(accuracy_score(y[te], pred)),
                "macro_f1": float(f1_score(y[te], pred, average="macro")),
            })
            print(rows[-1], flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results/metrics/pir_leave_one_arch.csv", index=False)
    lines = ["# PIR prototype: leave-one-architecture-out", "",
             "Release classes from architecture rules: 0 slow, 1 medium, 2 fast.", "",
             "| held-out architecture | n | Morgan acc | Mechanistic acc | Hybrid acc |",
             "|---|---:|---:|---:|---:|"]
    for arch in sorted(df.heldout.unique()):
        sub = df[df.heldout == arch].set_index("features")
        lines.append(f"| {arch} | {int(sub['n'].iloc[0])} | {sub.loc['morgan','accuracy']:.3f} | "
                     f"{sub.loc['mechanistic','accuracy']:.3f} | {sub.loc['hybrid','accuracy']:.3f} |")
    lines += ["", "| held-out architecture | n | Morgan F1 | Mechanistic F1 | Hybrid F1 |",
              "|---|---:|---:|---:|---:|"]
    for arch in sorted(df.heldout.unique()):
        sub = df[df.heldout == arch].set_index("features")
        lines.append(f"| {arch} | {int(sub['n'].iloc[0])} | {sub.loc['morgan','macro_f1']:.3f} | "
                     f"{sub.loc['mechanistic','macro_f1']:.3f} | {sub.loc['hybrid','macro_f1']:.3f} |")
    lines += ["", "## Interpretation", "",
              "- Mechanistic features encode linkage type, ester/amide/carbonate/carbamate counts,",
              "  steric/electronic descriptors and neighboring-group flags.",
              "- If hybrid > Morgan on held-out architectures, the physics prior helps OOD.",
              "- Labels are rule-based, so high accuracy is rule reproduction, not experimental kinetics.",
              ""]
    (ROOT / args.out).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
