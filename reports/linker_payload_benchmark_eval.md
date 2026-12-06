# Linker-payload benchmark: model evaluation (v1 — superseded)

> **Superseded by v2:** [`linker_payload_benchmark_eval_v2.md`](linker_payload_benchmark_eval_v2.md).
> v1 used a wrong CID for MC-beta-glucuronide-MMAE and a misattributed
> Val-Cit-PABC-SN38 row. Do not cite its AUC numbers; use v2.

## Task

Rank known **soluble** linker-payloads above known **insoluble** ones. This is a hard out-of-domain test: all compounds are large linker-payloads, while the models were trained on small molecules.

- Soluble: 4; insoluble: 4
- Pairs: 16

## Results

| model | AUC | pairwise accuracy |
|---|---:|---:|
| chemprop | 0.938 | 0.938 |
| xgboost | 0.688 | 0.688 |
| esol | 0.688 | 0.688 |
| tpsa | 0.688 | 0.688 |
| clogp | 0.625 | 0.625 |
| mw | 0.375 | 0.375 |

## Predictions

| compound | label | measured | Chemprop | XGBoost | ESOL | cLogP | TPSA |
|---|---|---:|---:|---:|---:|---:|---:|
| zovodotin (MT-VC-ZD2044) | soluble | 50 mM | -2.32 | -2.97 | -6.15 | 1.52 | 362 |
| Mal-PEG2-GGFG-exatecan | soluble | 50 mM | -3.28 | -2.40 | -4.97 | -0.54 | 341 |
| Mal-PEG8-VC-PAB-MMAE | soluble | 50 mM | -1.63 | -3.76 | -8.66 | 4.04 | 421 |
| CL2A-SN38 | soluble | 50 mM | -1.39 | -3.40 | -8.03 | 3.17 | 411 |
| vedotin (MC-VC-PAB-MMAE) | insoluble | insoluble | -3.81 | -3.82 | -8.79 | 5.08 | 347 |
| APL-1091 (MC-EXO-EEVC-MMAE) | insoluble | insoluble | -3.20 | -3.06 | -8.73 | 3.06 | 509 |
| mafodotin (MC-MMAF) | insoluble | insoluble | -3.33 | -5.32 | -6.27 | 3.83 | 212 |
| deruxtecan (MC-GGFG-DXd) | insoluble | insoluble | -3.58 | -2.42 | -5.19 | 0.28 | 303 |
| APL-1092 (MC-EXO-EEVC-exatecan) | conditional | 30 mM (acetate) | -3.69 | -2.74 | -7.54 | 1.93 | 461 |
| MC-beta-glucuronide-MMAE | conditional | acetate only | -3.05 | -2.98 | -6.41 | 2.43 | 310 |
| EZN-2208 (PEG-Gly-SN38) | soluble_relative | 400–1000x (relative) | -2.67 | -3.24 | -14.86 | 5.99 | 630 |

## Interpretation

- AUC 1.0 = perfect ranking; 0.5 = random.
- If Chemprop/XGBoost are near 0.5, the small-molecule model has not learned the linker hydrophilicity prior.
- If cLogP is near 0.5, it confirms the literature observation that ALogP alone is insufficient.
- The benchmark is small (n≈9); treat it as a directional test, not a precise estimate.

## Files

- `results/metrics/linker_payload_benchmark_metrics.csv`
- `results/predictions/linker_payload_benchmark_predictions.csv`