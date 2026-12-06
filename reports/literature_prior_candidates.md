# Literature prior on the top-20 candidates

Rule-based sanity check, not a model. Scores are relative, not absolute.

- Candidates passing (`literature_prior >= 2`): **20/20**

| rank | ID | architecture | pred logS | PEG | piperazine | prior | pass |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | EXP-00618 | A_amide_carbonate | -3.08 | 4 | 0 | 3 | yes |
| 2 | PILOT-0026 | A_amide_carbonate | -3.24 | 5 | 0 | 3 | yes |
| 3 | EXP-00615 | A_amide_carbonate | -3.28 | 2 | 1 | 3 | yes |
| 4 | EXP-00221 | A_amide_carbonate | -3.41 | 2 | 0 | 3 | yes |
| 5 | EXP-00607 | A_amide_carbonate | -3.55 | 2 | 0 | 3 | yes |
| 6 | EXP-00596 | A_amide_carbonate | -3.67 | 1 | 1 | 3 | yes |
| 7 | PILOT-0025 | A_amide_carbonate | -3.68 | 4 | 0 | 3 | yes |
| 8 | EXP-00530 | A_amide_carbonate | -3.69 | 0 | 2 | 3 | yes |
| 9 | EXP-00624 | A_amide_carbonate | -3.77 | 3 | 0 | 3 | yes |
| 10 | EXP-00332 | A_amide_carbonate | -3.84 | 2 | 0 | 3 | yes |
| 11 | EXP-00522 | A_amide_carbonate | -3.87 | 0 | 1 | 3 | yes |
| 12 | EXP-00326 | A_amide_carbonate | -3.89 | 0 | 1 | 3 | yes |
| 13 | EXP-00608 | A_amide_carbonate | -3.89 | 2 | 0 | 3 | yes |
| 14 | EXP-00621 | A_amide_carbonate | -3.97 | 2 | 0 | 3 | yes |
| 15 | EXP-00733 | A_amide_carbonate | -4.05 | 0 | 1 | 3 | yes |
| 16 | EXP-00571 | A_amide_carbonate | -4.09 | 0 | 1 | 3 | yes |
| 17 | EXP-00333 | A_amide_carbonate | -4.09 | 2 | 0 | 3 | yes |
| 18 | EXP-00327 | A_amide_carbonate | -4.13 | 0 | 1 | 3 | yes |
| 19 | EXP-00523 | A_amide_carbonate | -4.16 | 0 | 1 | 3 | yes |
| 20 | EXP-00589 | A_amide_carbonate | -4.35 | 1 | 0 | 3 | yes |

## Interpretation

- The top-20 is dominated by `A_amide_carbonate` with PEG/piperazine; the literature prior is consistent.
- A low prior score is a flag to inspect the structure, not an automatic reject.
- The score is deliberately simple so a chemist can audit it.

## Files

- `results/metrics/literature_prior_top20.csv`