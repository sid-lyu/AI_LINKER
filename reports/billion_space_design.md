# 10^9-scale conjugate space: design and limits

## Current state

- Materialized library: **882,073** unique conjugates.
- 2-fragment: 94,783; 3-fragment: 808,720; merged/deduplicated.

## Can we materialize 10^9?

No, not on this machine:

- SMILES CSV alone: ~200 GB; with descriptors ~1 TB; available disk ~242 GB.
- Enumeration at the measured 3-fragment rate: ~4 days (8 workers).
- Chemprop scoring at 165 molecules/s: ~70 days.

This is exactly why Enamine REAL, V-SYNTHES2, and SpaceHASTEN use
**non-enumerated / synthon-based search** instead of materializing the space.

## Space-size options

Yield estimate from the 3-fragment run: **29.6%** of theoretical combinations survive validity/dedup filters.

| fragments | positions | theoretical space | estimated valid/unique | storage (GB) | enum (h, 8 workers) | Chemprop (days) |
|---:|---:|---:|---:|---:|---:|---:|
| 45 | 2 | 6.08e+04 | 1.80e+04 | 0 | 0.0 | 0.0 |
| 45 | 3 | 2.73e+06 | 8.09e+05 | 1 | 0.1 | 0.1 |
| 45 | 4 | 1.23e+08 | 3.64e+07 | 25 | 3.8 | 2.5 |
| 45 | 5 | 5.54e+09 | 1.64e+09 | 1146 | 171.4 | 114.7 |
| 80 | 2 | 1.92e+05 | 5.68e+04 | 0 | 0.0 | 0.0 |
| 80 | 3 | 1.54e+07 | 4.54e+06 | 3 | 0.5 | 0.3 |
| 80 | 4 | 1.23e+09 | 3.64e+08 | 254 | 38.1 | 25.5 |
| 80 | 5 | 9.83e+10 | 2.91e+10 | 20357 | 3044.6 | 2036.6 |
| 104 | 2 | 3.24e+05 | 9.60e+04 | 0 | 0.0 | 0.0 |
| 104 | 3 | 3.37e+07 | 9.98e+06 | 7 | 1.0 | 0.7 |
| 104 | 4 | 3.51e+09 | 1.04e+09 | 727 | 108.7 | 72.7 |
| 104 | 5 | 3.65e+11 | 1.08e+11 | 75583 | 11304.2 | 7561.6 |

## Recommended design

- **104 fragments x 4 linker positions x 5 linker classes x 6 architectures**
- Theoretical space: **3.51e+09**; estimated valid/unique: **1.04e+09** — i.e. ~10^9.
- Do **not** materialize it. Use a non-enumerated search:
  1. sample 10^6 random 4-fragment combinations as a training/validation set;
  2. train a cheap surrogate (fragment-level rules + XGBoost) on a small Chemprop seed;
  3. search the space with beam search / genetic algorithm / synthon replacement;
  4. assemble and score only the top 10^4–10^5 candidates;
  5. run Chemprop on the top 10^3 and rank.

This is the same logic as V-SYNTHES2 (173B synthon space) and SpaceHASTEN (48B non-enumerated space).

## What the paper can claim

- **"We searched a virtual combinatorial space of ~10^9 conjugates"** — true if the search samples the space.
- **"We enumerated 10^9 molecules"** — false; do not claim it.
- Report the sampling/search coverage, the surrogate recall, and the experimental validation.

## Files

- `results/metrics/billion_space_design.csv`
- `reports/billion_space_design.md`