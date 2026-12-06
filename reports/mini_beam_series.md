# Mini-BEAM series

## Design

- A architecture: MSA-2 amide + SN38 carbonate (no MSA-2 ester, no lactonization).
- 1-2 piperazine/morpholine rings + 0-1 tertiary sulfonamide + 0-2 short PEG/alkyl spacers.
- Stable **O-CH2-CH2-N** carbonate spacer; no O-CH2-N hemiaminal.
- Target: MW 1,000-1,100, TPSA 210-240, RotBonds <=20.

Linkers: **35 / 35** valid.
Conjugates assembled: **35**.
Pass design filter (MW<=1100, TPSA 200-250, RotBonds<=20, synth>=0.4): **14**.

## Top 20 by conservative LCB

| ID | MW | cLogP | TPSA | HBD | HBA | RotBonds | synth_score | pred_logS | xgb_logS | esol_logS | pred_std | disagreement | lcb |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MINI-0011 | 939.06 | 4.24 | 208.37 | 2.00 | 16.00 | 17.00 | 0.62 | -3.74 | -3.46 | -7.49 | 0.22 | 0.24 | 1.08 |
| MINI-0025 | 1003.17 | 4.44 | 225.44 | 2.00 | 17.00 | 20.00 | 0.61 | -4.31 | -3.51 | -7.80 | 0.22 | 0.53 | -0.01 |
| MINI-0018 | 974.12 | 4.59 | 222.20 | 2.00 | 17.00 | 19.00 | 0.62 | -4.30 | -3.74 | -7.79 | 0.23 | 0.35 | -0.07 |
| MINI-0014 | 960.10 | 4.20 | 222.20 | 2.00 | 17.00 | 18.00 | 0.62 | -4.26 | -3.53 | -7.53 | 0.24 | 0.67 | -0.12 |
| MINI-0021 | 989.14 | 4.05 | 225.44 | 2.00 | 17.00 | 19.00 | 0.61 | -4.28 | -4.08 | -7.54 | 0.21 | 0.73 | -0.24 |
| MINI-0020 | 981.14 | 4.88 | 200.53 | 2.00 | 17.00 | 18.00 | 0.58 | -3.97 | -3.60 | -8.07 | 0.33 | 0.64 | -0.35 |
| MINI-0024 | 1003.17 | 4.44 | 225.44 | 2.00 | 17.00 | 20.00 | 0.61 | -4.40 | -3.51 | -7.80 | 0.24 | 0.61 | -0.36 |
| MINI-0009 | 925.03 | 4.84 | 208.37 | 2.00 | 15.00 | 15.00 | 0.62 | -4.49 | -3.87 | -7.91 | 0.22 | 0.40 | -0.47 |
| MINI-0026 | 1005.14 | 3.98 | 234.67 | 2.00 | 17.00 | 20.00 | 0.61 | -4.28 | -3.52 | -7.52 | 0.35 | 0.69 | -0.85 |
| MINI-0019 | 975.11 | 4.35 | 225.44 | 2.00 | 16.00 | 18.00 | 0.62 | -4.50 | -3.48 | -7.71 | 0.29 | 0.76 | -0.86 |
| MINI-0023 | 995.16 | 5.27 | 200.53 | 2.00 | 17.00 | 19.00 | 0.57 | -4.08 | -4.14 | -8.33 | 0.34 | 0.82 | -0.96 |
| MINI-0015 | 961.08 | 3.96 | 225.44 | 2.00 | 16.00 | 17.00 | 0.62 | -4.44 | -3.87 | -7.45 | 0.30 | 0.95 | -1.05 |
| MINI-0008 | 913.01 | 5.28 | 203.28 | 2.00 | 16.00 | 18.00 | 0.59 | -4.53 | -4.04 | -7.92 | 0.33 | 0.33 | -1.23 |
| MINI-0016 | 962.07 | 4.09 | 231.43 | 2.00 | 17.00 | 17.00 | 0.57 | -4.72 | -3.76 | -7.53 | 0.26 | 1.07 | -1.28 |

## Reference candidates

| ID | MW | TPSA | RotBonds | pred_logS | xgb_logS | esol_logS |
|---|---|---|---|---|---|---|
| PILOT-0026 | 976.07 | 227.73 | 27.00 | -3.24 | -4.12 | -7.69 |
| EXP-00615 | 1014.16 | 215.75 | 25.00 | -3.28 | -4.15 | -8.03 |
| BEAM-000134 | 1213.49 | 238.40 | 22.00 | -2.62 | -3.59 | -8.41 |

## How to read

- The mini-BEAM series asks whether the polar piperazine/sulfonamide motif can retain the predicted solubility advantage at lower MW/TPSA.
- Compare the top mini-BEAM entries with EXP-00615 (MW 1,014) and BEAM-000134 (MW 1,213).
- If a mini-BEAM candidate has Chemprop/XGBoost close to BEAM-000134 but MW <=1,100 and TPSA <=240, it is a genuine improvement.

## Conclusion

- Best mini-BEAM Chemprop: **-3.74**; best XGBoost: **-3.46**.
- The compact series did **not** retain BEAM-000134's Chemprop advantage (−2.62); its best Chemprop is worse than EXP-00615 (−3.28) and PILOT-0026 (−3.24).
- It does improve XGBoost relative to the references (−3.46 vs −4.12/−4.15), so the models disagree.
- Interpretation: the compact polar motif is a **size/permeability trade-off**, not a solubility win. The Chemprop benefit of BEAM-000134 may require the larger poly-piperazine structure, or may be a model artifact.
- Recommendation: keep EXP-00615 in the first batch; consider the compact MINI-0011/MINI-0020 as permeability-friendly backups; treat BEAM-000134 as a second-round lead, not a first-batch candidate.

## Caveats

- Predictions, not experiments.
- The design filter is conservative; some good candidates may be excluded.
- Synthesis and permeability still need experimental validation.

## Files

- `data/processed/mini_beam_conjugates.csv`
- `data/processed/mini_beam_shortlist.csv`
- `results/predictions/mini_beam_chemprop.csv`
- `results/metrics/mini_beam_ranked.csv`
- `results/metrics/mini_beam_filtered.csv`