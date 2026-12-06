#!/usr/bin/env python3
"""Build a leakage-free merged train/valid split for retraining Chemprop.

Goal:
    current model: AqSolDB train 8,095 -> AqSolDB test 950 (RMSE 1.006)
    retrained model: merged 22,901 (minus AqSolDB test + test scaffolds)
                     -> same AqSolDB test 950

The strict split removes:
    - exact AqSolDB test compounds (InChIKey);
    - any merged compound sharing a Murcko scaffold with an AqSolDB test compound.

Outputs:
    data/processed/merged_train_strict.csv
    data/processed/merged_valid_strict.csv
    data/processed/aqsoldb_test.csv
    reports/merged_split_report.md

Run:
    python scripts/24_build_merged_split.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import GroupShuffleSplit

RDLogger.DisableLog("rdApp.*")


def scaffold_key(smiles: str, inchikey: str) -> str:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return f"INVALID::{inchikey}"
    try:
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    except Exception:
        scaf = ""
    return scaf if scaf else f"ACYCLIC::{inchikey}"


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    merged = pd.read_csv(root / "data/processed/merged_solubility.csv")
    test = pd.read_csv(root / "data/processed/test.csv")

    print(f"merged: {len(merged):,}; test: {len(test):,}")
    test_keys = set(test["InChIKey"])
    exact_overlap = merged["InChIKey"].isin(test_keys).sum()
    print(f"merged rows with exact AqSolDB-test InChIKey: {exact_overlap:,}")

    # Compute scaffolds for merged
    merged["scaffold"] = [
        scaffold_key(smi, ik) for smi, ik in zip(merged["SMILES"], merged["InChIKey"])
    ]

    # Test scaffolds
    test_scaffolds = set()
    for smi, ik, scaf in zip(test["SMILES"], test["InChIKey"], test["murcko_scaffold"].fillna("")):
        key = scaf if scaf else f"ACYCLIC::{ik}"
        test_scaffolds.add(key)

    # Strict pool: no exact test compounds, no test scaffolds
    pool = merged[~merged["InChIKey"].isin(test_keys)].copy()
    strict = pool[~pool["scaffold"].isin(test_scaffolds)].copy()
    print(f"pool after exact removal: {len(pool):,}; strict after scaffold removal: {len(strict):,}")

    # Scaffold split train/valid on the strict pool
    gss = GroupShuffleSplit(n_splits=1, test_size=0.1, random_state=42)
    train_idx, valid_idx = next(gss.split(strict, groups=strict["scaffold"]))
    train = strict.iloc[train_idx].copy()
    valid = strict.iloc[valid_idx].copy()
    train["split"] = "train"
    valid["split"] = "valid"
    test_out = test.copy()
    test_out["split"] = "test"

    # Leakage checks
    train_keys = set(train["InChIKey"])
    valid_keys = set(valid["InChIKey"])
    train_scafs = set(train["scaffold"])
    valid_scafs = set(valid["scaffold"])
    exact_test_overlap = len((train_keys | valid_keys) & test_keys)
    scaffold_test_overlap = len((train_scafs | valid_scafs) & test_scaffolds)

    print(f"train: {len(train):,}; valid: {len(valid):,}")
    print(f"exact test overlap (train/valid): {exact_test_overlap}")
    print(f"scaffold test overlap (train/valid): {scaffold_test_overlap}")

    # Save
    train[["ID", "SMILES", "logS", "split", "sources"]].to_csv(
        root / "data/processed/merged_train_strict.csv", index=False
    )
    valid[["ID", "SMILES", "logS", "split", "sources"]].to_csv(
        root / "data/processed/merged_valid_strict.csv", index=False
    )
    test_out[["ID", "SMILES", "logS", "split"]].to_csv(
        root / "data/processed/aqsoldb_test.csv", index=False
    )

    # Report
    lines = [
        "# Merged retraining split",
        "",
        "## Purpose",
        "",
        "Test whether 2-3x more labeled data improves the AqSolDB test performance.",
        "The split is strict: no exact AqSolDB test compound and no AqSolDB test scaffold in train/valid.",
        "",
        "## Sizes",
        "",
        f"- Merged unique compounds: **{len(merged):,}**",
        f"- Merged rows with exact AqSolDB test InChIKey: **{exact_overlap:,}** (removed)",
        f"- Pool after exact removal: **{len(pool):,}**",
        f"- Strict pool after test-scaffold removal: **{len(strict):,}**",
        f"- Train: **{len(train):,}**",
        f"- Valid: **{len(valid):,}**",
        f"- AqSolDB test: **{len(test):,}**",
        "",
        "## Leakage checks",
        "",
        f"- Exact test overlap in train/valid: **{exact_test_overlap}**",
        f"- Test-scaffold overlap in train/valid: **{scaffold_test_overlap}**",
        "",
        "## Files",
        "",
        "- `data/processed/merged_train_strict.csv`",
        "- `data/processed/merged_valid_strict.csv`",
        "- `data/processed/aqsoldb_test.csv`",
    ]
    (root / "reports/merged_split_report.md").write_text("\n".join(lines), encoding="utf-8")
    print("Wrote reports/merged_split_report.md")


if __name__ == "__main__":
    main()
