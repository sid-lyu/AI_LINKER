# Merged retraining split

## Purpose

Test whether 2-3x more labeled data improves the AqSolDB test performance.
The split is strict: no exact AqSolDB test compound and no AqSolDB test scaffold in train/valid.

## Sizes

- Merged unique compounds: **22,901**
- Merged rows with exact AqSolDB test InChIKey: **910** (removed)
- Pool after exact removal: **21,991**
- Strict pool after test-scaffold removal: **21,533**
- Train: **19,352**
- Valid: **2,181**
- AqSolDB test: **950**

## Leakage checks

- Exact test overlap in train/valid: **0**
- Test-scaffold overlap in train/valid: **0**

## Files

- `data/processed/merged_train_strict.csv`
- `data/processed/merged_valid_strict.csv`
- `data/processed/aqsoldb_test.csv`