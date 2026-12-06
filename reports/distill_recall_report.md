# Oracle distillation for recall

This experiment asks whether a cheap surrogate trained on a **small seed set**
can recover the expensive oracle's top-K on the rest of the library.
It mirrors the Deep Docking / HASTEN recall setup.

## Design

- Library: 8,214 expanded conjugates.
- Oracle: Chemprop ensemble composite (or logS-only).
- Seed fractions: 1%, 2.5%, 5%, 10%, 20%.
- Cheap model: XGBoost on 30 RDKit descriptors; target = oracle score.
- Repeats: 5 random seeds; mean ± std reported.
- Held-out oracle top-K is computed only on the held-out set.

## Composite-oracle results

| seed_frac | budget_frac | channel | recall_mean | recall_std | ef |
|---|---|---|---|---|---|
| 1.0% | 1.0% | distilled_surrogate | 0.348 | 0.072 | 34.8 |
| 1.0% | 1.0% | global_surrogate | 0.012 | 0.000 | 1.2 |
| 1.0% | 1.0% | hybrid | 0.170 | 0.006 | 17.0 |
| 1.0% | 1.0% | random | 0.007 | 0.017 | 0.7 |
| 1.0% | 1.0% | rules | 0.183 | 0.006 | 18.3 |
| 1.0% | 2.5% | distilled_surrogate | 0.535 | 0.112 | 21.4 |
| 1.0% | 2.5% | global_surrogate | 0.147 | 0.002 | 5.9 |
| 1.0% | 2.5% | hybrid | 0.271 | 0.003 | 10.8 |
| 1.0% | 2.5% | random | 0.029 | 0.008 | 1.1 |
| 1.0% | 2.5% | rules | 0.342 | 0.004 | 13.7 |
| 1.0% | 5.0% | distilled_surrogate | 0.635 | 0.050 | 12.7 |
| 1.0% | 5.0% | global_surrogate | 0.299 | 0.001 | 6.0 |
| 1.0% | 5.0% | hybrid | 0.411 | 0.004 | 8.2 |
| 1.0% | 5.0% | random | 0.052 | 0.008 | 1.0 |
| 1.0% | 5.0% | rules | 0.465 | 0.001 | 9.3 |
| 1.0% | 10.0% | distilled_surrogate | 0.729 | 0.019 | 7.3 |
| 1.0% | 10.0% | global_surrogate | 0.379 | 0.003 | 3.8 |
| 1.0% | 10.0% | hybrid | 0.576 | 0.002 | 5.8 |
| 1.0% | 10.0% | random | 0.102 | 0.009 | 1.0 |
| 1.0% | 10.0% | rules | 0.569 | 0.001 | 5.7 |
| 2.5% | 1.0% | distilled_surrogate | 0.435 | 0.072 | 43.5 |
| 2.5% | 1.0% | global_surrogate | 0.013 | 0.000 | 1.2 |
| 2.5% | 1.0% | hybrid | 0.175 | 0.009 | 17.5 |
| 2.5% | 1.0% | random | 0.022 | 0.016 | 2.2 |
| 2.5% | 1.0% | rules | 0.185 | 0.010 | 18.5 |
| 2.5% | 2.5% | distilled_surrogate | 0.618 | 0.049 | 24.7 |
| 2.5% | 2.5% | global_surrogate | 0.142 | 0.004 | 5.7 |
| 2.5% | 2.5% | hybrid | 0.270 | 0.005 | 10.8 |
| 2.5% | 2.5% | random | 0.029 | 0.008 | 1.2 |
| 2.5% | 2.5% | rules | 0.338 | 0.007 | 13.5 |
| 2.5% | 5.0% | distilled_surrogate | 0.687 | 0.014 | 13.7 |
| 2.5% | 5.0% | global_surrogate | 0.303 | 0.003 | 6.1 |
| 2.5% | 5.0% | hybrid | 0.412 | 0.004 | 8.2 |
| 2.5% | 5.0% | random | 0.052 | 0.008 | 1.0 |
| 2.5% | 5.0% | rules | 0.463 | 0.005 | 9.3 |
| 2.5% | 10.0% | distilled_surrogate | 0.791 | 0.020 | 7.9 |
| 2.5% | 10.0% | global_surrogate | 0.382 | 0.002 | 3.8 |
| 2.5% | 10.0% | hybrid | 0.578 | 0.002 | 5.8 |
| 2.5% | 10.0% | random | 0.099 | 0.006 | 1.0 |
| 2.5% | 10.0% | rules | 0.568 | 0.003 | 5.7 |
| 5.0% | 1.0% | distilled_surrogate | 0.454 | 0.083 | 45.4 |
| 5.0% | 1.0% | global_surrogate | 0.013 | 0.000 | 1.3 |
| 5.0% | 1.0% | hybrid | 0.177 | 0.006 | 17.7 |
| 5.0% | 1.0% | random | 0.010 | 0.017 | 1.0 |
| 5.0% | 1.0% | rules | 0.187 | 0.011 | 18.7 |
| 5.0% | 2.5% | distilled_surrogate | 0.643 | 0.051 | 25.7 |
| 5.0% | 2.5% | global_surrogate | 0.145 | 0.013 | 5.8 |
| 5.0% | 2.5% | hybrid | 0.275 | 0.011 | 11.0 |
| 5.0% | 2.5% | random | 0.025 | 0.014 | 1.0 |
| 5.0% | 2.5% | rules | 0.344 | 0.008 | 13.7 |
| 5.0% | 5.0% | distilled_surrogate | 0.714 | 0.020 | 14.3 |
| 5.0% | 5.0% | global_surrogate | 0.306 | 0.002 | 6.1 |
| 5.0% | 5.0% | hybrid | 0.413 | 0.004 | 8.3 |
| 5.0% | 5.0% | random | 0.048 | 0.010 | 1.0 |
| 5.0% | 5.0% | rules | 0.465 | 0.002 | 9.3 |
| 5.0% | 10.0% | distilled_surrogate | 0.821 | 0.011 | 8.2 |
| 5.0% | 10.0% | global_surrogate | 0.381 | 0.003 | 3.8 |
| 5.0% | 10.0% | hybrid | 0.574 | 0.004 | 5.7 |
| 5.0% | 10.0% | random | 0.098 | 0.006 | 1.0 |
| 5.0% | 10.0% | rules | 0.567 | 0.005 | 5.7 |
| 10.0% | 1.0% | distilled_surrogate | 0.592 | 0.084 | 59.2 |
| 10.0% | 1.0% | global_surrogate | 0.016 | 0.006 | 1.6 |
| 10.0% | 1.0% | hybrid | 0.184 | 0.020 | 18.4 |
| 10.0% | 1.0% | random | 0.011 | 0.011 | 1.1 |
| 10.0% | 1.0% | rules | 0.192 | 0.018 | 19.2 |
| 10.0% | 2.5% | distilled_surrogate | 0.714 | 0.019 | 28.5 |
| 10.0% | 2.5% | global_surrogate | 0.154 | 0.008 | 6.1 |
| 10.0% | 2.5% | hybrid | 0.281 | 0.023 | 11.2 |
| 10.0% | 2.5% | random | 0.022 | 0.011 | 0.9 |
| 10.0% | 2.5% | rules | 0.337 | 0.009 | 13.5 |
| 10.0% | 5.0% | distilled_surrogate | 0.744 | 0.012 | 14.9 |
| 10.0% | 5.0% | global_surrogate | 0.307 | 0.007 | 6.1 |
| 10.0% | 5.0% | hybrid | 0.414 | 0.007 | 8.3 |
| 10.0% | 5.0% | random | 0.048 | 0.012 | 1.0 |
| 10.0% | 5.0% | rules | 0.462 | 0.006 | 9.2 |
| 10.0% | 10.0% | distilled_surrogate | 0.838 | 0.011 | 8.4 |
| 10.0% | 10.0% | global_surrogate | 0.376 | 0.005 | 3.8 |
| 10.0% | 10.0% | hybrid | 0.572 | 0.003 | 5.7 |
| 10.0% | 10.0% | random | 0.106 | 0.004 | 1.1 |
| 10.0% | 10.0% | rules | 0.568 | 0.009 | 5.7 |
| 20.0% | 1.0% | distilled_surrogate | 0.667 | 0.030 | 66.7 |
| 20.0% | 1.0% | global_surrogate | 0.012 | 0.007 | 1.2 |
| 20.0% | 1.0% | hybrid | 0.182 | 0.028 | 18.2 |
| 20.0% | 1.0% | random | 0.009 | 0.020 | 0.9 |
| 20.0% | 1.0% | rules | 0.188 | 0.008 | 18.8 |
| 20.0% | 2.5% | distilled_surrogate | 0.734 | 0.017 | 29.4 |
| 20.0% | 2.5% | global_surrogate | 0.144 | 0.016 | 5.8 |
| 20.0% | 2.5% | hybrid | 0.284 | 0.018 | 11.4 |
| 20.0% | 2.5% | random | 0.018 | 0.010 | 0.7 |
| 20.0% | 2.5% | rules | 0.340 | 0.009 | 13.6 |
| 20.0% | 5.0% | distilled_surrogate | 0.764 | 0.011 | 15.3 |
| 20.0% | 5.0% | global_surrogate | 0.309 | 0.018 | 6.2 |
| 20.0% | 5.0% | hybrid | 0.420 | 0.011 | 8.4 |
| 20.0% | 5.0% | random | 0.036 | 0.010 | 0.7 |
| 20.0% | 5.0% | rules | 0.469 | 0.012 | 9.4 |
| 20.0% | 10.0% | distilled_surrogate | 0.857 | 0.007 | 8.6 |
| 20.0% | 10.0% | global_surrogate | 0.384 | 0.004 | 3.8 |
| 20.0% | 10.0% | hybrid | 0.573 | 0.009 | 5.7 |
| 20.0% | 10.0% | random | 0.090 | 0.006 | 0.9 |
| 20.0% | 10.0% | rules | 0.570 | 0.003 | 5.7 |

## Interpretation

- If the distilled surrogate approaches the oracle recall, the cascade can run the GNN on a small seed and use the cheap model for the rest.
- The seed size controls the trade-off: too small and the surrogate overfits; large enough and it captures the oracle's ranking.
- The rules and global-surrogate channels are trained/defined without any oracle labels; they are the cold-start baselines.
- Compare the distilled surrogate to the global surrogate to see the value of **in-domain oracle labels**.

## Caveats

- The oracle is a Chemprop ensemble trained on small molecules, not experimental truth.
- The descriptors are 2D and may not capture linker conformation/release chemistry.
- This is a silver-oracle experiment; prospective wet-lab validation is required.

## Files

- `results/metrics/distill_recall_metrics.csv`
- `results/metrics/distill_recall_summary.csv`
- `results/figures/distill_recall.png`