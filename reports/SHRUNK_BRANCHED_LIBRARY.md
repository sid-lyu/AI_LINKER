# Shrunk branched dual-prodrug library

**Date:** 2026-12-04

## Design change

The first branched library (no 20-OH filter) was too large/flexible (MW ~1,200,
RotBonds ~35) and produced no convergent SN38 candidate. This version shrinks it:

- **no PEG cap** (remaining branch OH stays free);
- **short PEG diacids** (1–3 EG) between MSA-2 and the branch;
- simple amino-diol/triol branches;
- MSA-2 attached by a **cleavable ester**;
- camptothecin attached by a **10-OH carbonate**;
- **camptothecin 20-OH must remain free** (topo-I activity filter).

## Library

| Stage | n |
|---|---:|
| Reaction products | 13,200 |
| Valid, unique, dual-core, 20-OH retained, MW 800–1,250 | **1,080** |
| Injectable window (MW ≤1,200, cLogP ≤7.5, TPSA ≥170, HBD ≤6, HBA ≤24, RotBonds ≤30, SA ≤5.5) | **982** |

- MW: mean 999, range 872–1,153;
- RotBonds: mean 22.6, range 16–30;
- SA: mean 5.1, range 4.5–5.5;
- CPT payloads: SN38 517, fluorinated camptothecin oxime (CID 176814637) 465.

This is a much more drug-like, injectable space than the previous 3,969-candidate
library, and it is the right scale for a focused experimental shortlist.

## Files

- `scripts/66_shrunk_branched_enum.py`
- `data/processed/shrunk_branched_library.csv` (1,080)
- `data/processed/shrunk_branched_filtered.csv` (982)
