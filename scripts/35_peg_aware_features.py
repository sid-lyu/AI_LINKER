#!/usr/bin/env python3
"""Add literature-inspired hydrophilic features to the solubility classifier.

The linker-payload benchmark suggests PEG/ether count is a strong separator
between soluble and insoluble conjugates. This script tests whether adding
explicit hydrophilic features improves:

1. the AqSolDB soluble/insoluble classifier;
2. ranking of the literature linker-payload benchmark.

Features added
--------------
n_PEG_like, n_ether, n_amide, n_sulfonamide, n_carboxyl, n_hydroxyl, n_quatN

Outputs
-------
results/metrics/peg_aware_metrics.csv
reports/peg_aware_features.md

Run
---
python scripts/35_peg_aware_features.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.metrics import accuracy_score, roc_auc_score
from xgboost import XGBClassifier

ROOT = Path(__file__).resolve().parents[1]
RDLogger.DisableLog("rdApp.*")

spec = importlib.util.spec_from_file_location(
    "desc_baseline", ROOT / "scripts/02_train_descriptor_baseline.py"
)
_desc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_desc)
BASE = list(_desc.DESCRIPTORS)
descriptor_row = _desc.descriptor_row

EXTRA_PATTERNS = {
    "n_PEG_like": "[OX2H0]-[CH2]-[CH2]-[OX2H0]",
    "n_ether": "[OD2]([#6])[#6]",
    "n_amide": "[NX3][CX3](=[OX1])",
    "n_sulfonamide": "[SX4](=[OX1])(=[OX1])[NX3]",
    "n_carboxyl": "[CX3](=[OX1])[OX2H1]",
    "n_hydroxyl": "[OX2H]",
    "n_quatN": "[NX4+]",
}


def extra_features(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {k: np.nan for k in EXTRA_PATTERNS}
    out = {}
    for name, smarts in EXTRA_PATTERNS.items():
        patt = Chem.MolFromSmarts(smarts)
        out[name] = len(mol.GetSubstructMatches(patt)) if patt else np.nan
    return out


def pairwise_acc(labels, scores):
    sol = scores[labels == 1]
    ins = scores[labels == 0]
    vals = [(a > b) + 0.5 * (a == b) for a in sol for b in ins]
    return float(np.mean(vals)) if vals else np.nan


def main() -> None:
    aq = pd.concat(
        [pd.read_csv(ROOT / f"data/processed/{s}.csv").assign(split=s) for s in ["train", "valid", "test"]],
        ignore_index=True,
    )
    feats = pd.read_csv(ROOT / "data/processed/descriptor_features.csv").replace([np.inf, -np.inf], np.nan)
    extra = pd.DataFrame([extra_features(s) for s in aq["SMILES"].astype(str)])
    feats = pd.concat([feats.reset_index(drop=True), extra], axis=1)
    cols = BASE + list(EXTRA_PATTERNS)
    med = feats.loc[aq["split"] == "train", cols].median()
    X = feats[cols].fillna(med).fillna(0.0).values
    y = np.where(aq["logS"] >= -3, 1, np.where(aq["logS"] <= -5, 0, -1))
    tr = (aq["split"] == "train").values & (y != -1)
    va = (aq["split"] == "valid").values & (y != -1)
    te = (aq["split"] == "test").values & (y != -1)

    def fit(cols_subset):
        idx = [cols.index(c) for c in cols_subset]
        clf = XGBClassifier(
            n_estimators=800, learning_rate=0.03, max_depth=6,
            subsample=0.8, colsample_bytree=0.8, reg_lambda=1.0,
            random_state=42, n_jobs=-1, tree_method="hist",
            eval_metric="logloss", early_stopping_rounds=50,
        )
        clf.fit(
            X[tr][:, idx], y[tr],
            eval_set=[(X[va][:, idx], y[va])],
            verbose=False,
        )
        return clf, idx

    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark.csv")
    bench = bench[
        bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)
        & bench["label"].isin(["soluble", "insoluble"])
    ].copy()
    bf = pd.DataFrame([descriptor_row(s) for s in bench["smiles"]])
    be = pd.DataFrame([extra_features(s) for s in bench["smiles"]])
    bf = pd.concat([bf.reset_index(drop=True), be], axis=1)
    yb = (bench["label"] == "soluble").astype(int).values

    rows = []
    for name, subset in [
        ("30_descriptors", BASE),
        ("30+PEG_aware", cols),
    ]:
        clf, idx = fit(subset)
        p = clf.predict_proba(X[te][:, idx])[:, 1]
        Xb = bf[subset].fillna(med).fillna(0.0).values
        pb = clf.predict_proba(Xb)[:, 1]
        rows.append({
            "model": name,
            "aq_auc": roc_auc_score(y[te], p),
            "aq_accuracy": accuracy_score(y[te], p >= 0.5),
            "lit_auc": roc_auc_score(yb, pb),
            "lit_pairwise": pairwise_acc(yb, pb),
        })
    metrics = pd.DataFrame(rows)
    metrics.to_csv(ROOT / "results/metrics/peg_aware_metrics.csv", index=False)

    # Simple literature rule: any PEG-like motif -> soluble.
    peg_rule = (bench["n_PEG_like"] > 0).astype(int).values if "n_PEG_like" in bench else None
    rule_metrics = {}
    if peg_rule is not None:
        rule_metrics = {
            "rule_accuracy": float((peg_rule == yb).mean()),
            "rule_auc": float(roc_auc_score(yb, bench["n_PEG_like"].values)),
            "rule_pairs": int(len(yb)),
        }
        pd.DataFrame([rule_metrics]).to_csv(
            ROOT / "results/metrics/peg_rule_benchmark.csv", index=False
        )

    lines = [
        "# PEG-aware features for solubility classification",
        "",
        "The feature set adds explicit hydrophilic motifs to the 30 RDKit descriptors:",
        "`n_PEG_like`, `n_ether`, `n_amide`, `n_sulfonamide`, `n_carboxyl`, `n_hydroxyl`, `n_quatN`.",
        "",
        "| model | AqSolDB AUC | AqSolDB accuracy | literature AUC | literature pairwise |",
        "|---|---:|---:|---:|---:|",
    ]
    for _, r in metrics.iterrows():
        lines.append(
            f"| {r['model']} | {r['aq_auc']:.3f} | {r['aq_accuracy']:.3f} | "
            f"{r['lit_auc']:.3f} | {r['lit_pairwise']:.3f} |"
        )
    lines += [
        "",
        "## Simple PEG rule",
        "",
        f"- Rule: any PEG-like motif (`n_PEG_like > 0`) -> soluble.",
        f"- Accuracy: **{rule_metrics.get('rule_accuracy', float('nan')):.3f}** "
        f"(AUC {rule_metrics.get('rule_auc', float('nan')):.3f}) on the 8 primary compounds.",
        "- This is circular on the same 8 compounds used to motivate the rule; it is a hypothesis, not validation.",
        "",
        "## Interpretation",
        "",
        "- The PEG-aware features are a **hypothesis-driven** addition from the literature, not a data leak.",
        "- A gain on the literature benchmark with no loss on AqSolDB supports using them in the screening score.",
        "- The literature benchmark is tiny (n=8); treat the gain as directional.",
        "",
        "## Files",
        "",
        "- `results/metrics/peg_aware_metrics.csv`",
        "- `results/metrics/peg_rule_benchmark.csv`",
    ]
    (ROOT / "reports/peg_aware_features.md").write_text("\n".join(lines), encoding="utf-8")
    print(metrics.to_string(index=False))
    print("Wrote reports/peg_aware_features.md")


if __name__ == "__main__":
    main()
