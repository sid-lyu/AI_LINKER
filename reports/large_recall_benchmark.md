# Recall benchmark at 10^5–10^6 scale

## Setup

- Full library: **882,073** conjugates.
- Broad developability filter: **257,215**.
- Seed (Chemprop labels): **2,572** (1% of broad).
- Held-out evaluation: **12,861** (5% of broad).
- Chemprop calls: **15,433** = **1.75%** of the full library.
- Distilled surrogate: XGBoost on 30 RDKit descriptors, target = Chemprop composite.

## Recall of the Chemprop top-K

| budget_frac | k | channel | recall | enrichment_factor |
|---|---|---|---|---|
| 1.0% | 129 | random | 0.016 | 1.6 |
| 1.0% | 129 | rules | 0.225 | 22.5 |
| 1.0% | 129 | distilled_surrogate | 0.705 | 70.5 |
| 2.5% | 322 | random | 0.031 | 1.2 |
| 2.5% | 322 | rules | 0.339 | 13.5 |
| 2.5% | 322 | distilled_surrogate | 0.764 | 30.6 |
| 5.0% | 643 | random | 0.048 | 1.0 |
| 5.0% | 643 | rules | 0.401 | 8.0 |
| 5.0% | 643 | distilled_surrogate | 0.810 | 16.2 |
| 10.0% | 1286 | random | 0.100 | 1.0 |
| 10.0% | 1286 | rules | 0.520 | 5.2 |
| 10.0% | 1286 | distilled_surrogate | 0.837 | 8.4 |

Distilled surrogate vs oracle Spearman: **0.973**.

## Interpretation

- The distilled surrogate is trained on only 1% of the broad set, yet it recovers a large fraction of the Chemprop top-K.
- Rules are a strong cold-start baseline, but they cannot capture the full multi-objective Chemprop ranking.
- This is the practical justification for the cascade: run the expensive model on a small seed, distill, and use the surrogate to recall the rest.
- Brute-force Chemprop on the full 882k library is ~89 min; the cascade uses ~2% of that.

## Caveats

- The oracle is Chemprop, not experimental truth.
- The seed/eval are random subsets of the broad filter; a different seed may change recall.
- The surrogate uses 2D descriptors only; it may miss linker conformation/release effects.

## Files

- `data/processed/large_recall_seed.csv`
- `data/processed/large_recall_eval.csv`
- `results/predictions/large_recall_seed_chemprop.csv`
- `results/predictions/large_recall_eval_chemprop.csv`
- `results/metrics/large_recall_benchmark.csv`
- `results/figures/large_recall_benchmark.png`