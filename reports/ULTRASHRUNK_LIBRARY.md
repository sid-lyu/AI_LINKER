# Ultra-shrunk branched library (last computational attempt)

**Date:** 2026-12-04

## Design

- MSA-2-COOH --ester--> branch OH (no PEG spacer);
- branch OH --carbonate--> SN38 10-OH;
- branch NH2 free;
- **SN38 only** (no other camptothecin analogs);
- camptothecin 20-OH retained.

## Library

| Stage | n |
|---|---:|
| Reaction products | 152 |
| Valid, unique, 20-OH retained, MW 700–1,050 | **34** |
| Window (MW ≤1,000, cLogP ≤7.5, TPSA ≥170, HBD ≤6, HBA ≤20, RotBonds ≤20, SA ≤5.0) | **34** |

- MW 786–836; RotBonds 13–15; SA 4.4–4.8; all SN38.
- These are the smallest, most drug-like branched MSA-2–SN38 candidates we can make
  with this chemistry.

## Result

- top 1% under ≥3 of 4 models: **0**;
- top 5% under ≥3 of 4: **0**;
- best mean percentile: **USR-0020, 12.87%**; all candidates are model-dependent.

Conclusion: even at MW ~800 and RotBonds ~14, the four models do not converge on any
MSA-2–SN38 branched candidate. The bottleneck is **out-of-domain / label scarcity**,
not molecular size; further shrinking is not expected to help.

Files: `scripts/68_ultrashrunk_enum.py`, `data/processed/ultrashrunk_filtered.csv`,
`results/predictions/ultrashrunk_ranked.csv`, `reports/ULTRASHRUNK_RANKING.md`.
