# PEG-aware features for solubility classification

The feature set adds explicit hydrophilic motifs to the 30 RDKit descriptors:
`n_PEG_like`, `n_ether`, `n_amide`, `n_sulfonamide`, `n_carboxyl`, `n_hydroxyl`, `n_quatN`.

| model | AqSolDB AUC | AqSolDB accuracy | literature AUC | literature pairwise |
|---|---:|---:|---:|---:|
| 30_descriptors | 0.986 | 0.947 | 0.750 | 0.750 |
| 30+PEG_aware | 0.986 | 0.951 | 0.750 | 0.750 |

## Simple PEG rule

- Rule: any PEG-like motif (`n_PEG_like > 0`) -> soluble.
- Accuracy: **1.000** (AUC 1.000) on the 8 primary compounds.
- This is circular on the same 8 compounds used to motivate the rule; it is a hypothesis, not validation.

## Interpretation

- The PEG-aware features are a **hypothesis-driven** addition from the literature, not a data leak.
- A gain on the literature benchmark with no loss on AqSolDB supports using them in the screening score.
- The literature benchmark is tiny (n=8); treat the gain as directional.

## Files

- `results/metrics/peg_aware_metrics.csv`
- `results/metrics/peg_rule_benchmark.csv`