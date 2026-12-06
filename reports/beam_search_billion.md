# Non-enumerated beam search over a ~10^9 conjugate space

## Space

- Fragments: **104**
- Linker positions: **4**
- Linker classes: 5; architectures: 6
- Theoretical space: **3.51e+09** (fragments^positions x 5 x 6).
- The space is **not materialized**; only beam linkers are assembled.

## Beam search

- Beam width: **500** per class.
- Partial linkers evaluated: ~780,000 (upper bound).
- Final linkers: **2,500**.
- Full conjugates assembled: **4,993**.
- Chemprop scored: **2,000**.

## Top 20 by conservative LCB

| ID | architecture | chemprop logS | surrogate | LCB |
|---|---|---:|---:|---:|
| BEAM-002463 | B_ester_carbonate | -3.20 | 1.51 | 2.24 |
| BEAM-000767 | B_ester_carbonate | -2.66 | 1.47 | 2.20 |
| BEAM-002901 | B_ester_carbonate | -3.19 | 1.50 | 2.18 |
| BEAM-002460 | B_ester_carbonate | -3.26 | 1.51 | 2.18 |
| BEAM-002361 | B_ester_carbonate | -3.13 | 1.51 | 2.16 |
| BEAM-002898 | B_ester_carbonate | -3.26 | 1.50 | 2.15 |
| BEAM-002894 | B_ester_carbonate | -3.25 | 1.50 | 2.15 |
| BEAM-002897 | B_ester_carbonate | -3.18 | 1.50 | 2.14 |
| BEAM-002461 | B_ester_carbonate | -3.29 | 1.51 | 2.10 |
| BEAM-002465 | B_ester_carbonate | -3.31 | 1.51 | 2.09 |
| BEAM-002462 | B_ester_carbonate | -3.18 | 1.49 | 2.08 |
| BEAM-002899 | B_ester_carbonate | -3.30 | 1.49 | 2.05 |
| BEAM-002895 | B_ester_carbonate | -3.29 | 1.49 | 2.05 |
| BEAM-002905 | B_ester_carbonate | -3.31 | 1.49 | 2.05 |
| BEAM-002359 | B_ester_carbonate | -3.24 | 1.51 | 2.03 |
| BEAM-002900 | B_ester_carbonate | -3.17 | 1.47 | 2.03 |
| BEAM-000768 | B_ester_carbonate | -2.69 | 1.45 | 2.03 |
| BEAM-002896 | B_ester_carbonate | -3.18 | 1.47 | 2.01 |
| BEAM-002638 | B_ester_carbonate | -3.13 | 1.48 | 2.01 |
| BEAM-002903 | B_ester_carbonate | -3.28 | 1.49 | 2.01 |

## Top 20 strict A candidates (first-batch chemistry)

**The strict A table is empty.** The 4-fragment beam linkers push A conjugates to MW 1,213–1,352 and RotBonds 29–36, outside the first-batch MW ≤1100 / RotBonds ≤30 filter. Under a relaxed MW ≤1300 filter, several A candidates beat PILOT-0026 on both Chemprop and XGBoost — see `reports/beam_search_billion_analysis.md`.

| ID | architecture | chemprop logS | surrogate | LCB | MW | cLogP | TPSA |
|---|---|---:|---:|---:|---:|---:|---:|

## What this demonstrates

- A **3.5e+09** combinatorial space was searched without enumerating it.
- Only **4,993** full conjugates were assembled and **2,000** were scored by Chemprop.
- This is the same non-enumerated logic as V-SYNTHES2 (173B) and SpaceHASTEN (48B), at a smaller scale.

## Caveats

- Beam search is a heuristic; it does not guarantee the global optimum.
- The partial-linker score is a cheap heuristic; the surrogate and Chemprop correct it at the full-conjugate stage.
- The surrogate is trained on Chemprop labels, not experiments.
- 4-fragment linkers are longer and may be harder to synthesize; top candidates need chemistry review.

## Files

- `data/processed/beam_linkers.csv`
- `data/processed/beam_conjugates.csv`
- `data/processed/beam_shortlist.csv`
- `results/predictions/beam_conjugates_chemprop.csv`
- `results/metrics/beam_search_top100.csv`
- `results/metrics/beam_search_top20_strict.csv`