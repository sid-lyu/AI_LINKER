# Focused branched dual-prodrug library

**Date:** 2026-12-04

## Design

```text
MSA-2-COOH --ester--> HO-PEG-COOH --amide--> branch NH2
branch OH --carbonate--> camptothecin-like phenol
remaining branch OH --ether--> PEG bromide
```

- MSA-2 attached through a **cleavable ester** on its carboxyl (not a stable amide),
  so free MSA-2 can be released; every candidate requires a release assay.
- Camptothecin-like payloads attached through the 10-OH as a **carbonate**.
- Branches: 10 amino-polyols (serinol, Tris, etc.); PEG diacids: 10; PEG caps: 10;
  camptothecin-like phenols: 9.

## Library size

| Stage | n |
|---|---:|
| Reaction products attempted | 87,000 |
| Valid, unique, dual-core, MW 700–1,400 | **23,494** |
| Free camptothecin **20-OH retained** (required for topo-I activity) | **4,787** |
| Injectable branched-prodrug window (MW ≤1,400, cLogP ≤7.5, TPSA ≥170, HBD ≤6, HBA ≤26, RotBonds ≤40, SA ≤6.0) | **3,969** |

The CPT payload set includes **SN38 (CID 104842)** and **topotecan (CID 60700)** plus eight
diverse camptothecin analogs with a free 10-OH. After the 20-OH filter, the library is
dominated by SN38 (1,965) and one fluorinated camptothecin analog (2,004); topotecan
candidates did not survive the 20-OH filter.

Most reaction products (18,707 / 23,494) had the camptothecin 20-OH modified by the
PEG/ester chemistry; they were removed because 20-O modification is likely to abolish
topoisomerase-I activity. This is a key activity-preservation filter.

MW after window: median ~1,200; RotBonds median ~35; SA median ~5.6. These are large,
flexible, injectable-space molecules, not oral drugs.

## Why not 10⁶

The earlier amino-acid-spacer pilot produced **200 valid out of 283,370 attempts (<0.1%)**.
The focused schema improves yield to ~32%, but the drug-like space is **10⁴–10⁵**, not
10⁸. Dual payloads already weigh ~700 Da; branch + PEG + two linkers consume the rest
of a reasonable MW budget.

## Files

- `scripts/64_focused_branched_enum.py`
- `data/processed/focused_branched_library_v2.csv` (23,494)
- `data/processed/focused_branched_filtered_v2.csv` (12,726)
- `reports/BRANCHED_PILOT.md` (earlier pilot)
