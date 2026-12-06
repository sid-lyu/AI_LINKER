# CLEAVER prototype: results

**Date:** 2026-12-07

## Design tested

CLEAVER = cleavage-aware assembly model:

- tokens: whole graph, up to 4 module graphs, up to 8 cleavage-site tokens,
  chemistry prior, descriptor vector;
- transformer mixing;
- heads: solubility (mean/logvar), release (3-class), stability (binary),
  cleavage-site type (6 classes: 0 negative, 1–5 pattern types).

Training:

- AqSolDB 8,095 / 935 / 950;
- 12,000 virtual conjugates (10,800 train / 1,200 valid);
- loss = solubility NLL + 0.5 release CE + 0.5 stability BCE + 0.3 cleavage CE;
- 12 epochs, hidden 128, ~0.99M parameters.

## Results

| metric | value |
|---|---:|
| AqSolDB valid solubility RMSE (best) | **1.109** |
| AqSolDB test solubility RMSE | **1.359** |
| Virtual valid release accuracy | **0.9975** |
| Virtual valid release macro F1 | **0.9969** |
| Virtual valid stability accuracy | **1.000** |
| Virtual valid cleavage accuracy | **1.000** |

## Honest interpretation

1. **Release/stability/cleavage metrics are near-perfect because the labels are rules.**
   The model is reproducing the injected rules, not predicting experimental kinetics.
2. **Cleavage-site prediction is trivial in this setup**: the token features
   (two atom feature vectors + bond features) already identify ester/amide patterns;
   the model does not have to learn hard chemistry.
3. **Solubility got worse**: test RMSE 1.359 vs Chemprop 1.006 / MOSAIC 1.004.
   The cleavage-aware architecture did **not** improve the solubility head; adding
   auxiliary tasks and tokens may have overfit the small AqSolDB set.
4. **This is a negative result for CLEAVER as implemented.** The concept (cleavage-aware
   assembly representation) is not validated by these experiments.

## What would be needed to test CLEAVER properly

- **Real cleavage/release labels** (LC-MS half-lives), not rule labels;
- a **harder cleavage task** (e.g., predict which bond breaks among many similar esters);
- a larger and more diverse solubility training set;
- ablation: same model without cleavage tokens/head, to isolate the effect;
- external benchmark on known prodrugs/linkers.

## Files

- `scripts/cleaver_core.py`
- `scripts/71_train_cleaver.py`
- `models/cleaver_proto.pt`
- `results/metrics/cleaver_test.json`
