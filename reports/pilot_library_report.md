# Pilot MSA-2–linker–SN38 library report

## Library

- **207 unique conjugates** assembled from 116 unique linker building blocks.
- MW range: 725.8–977.1
- cLogP range: 3.80–9.50
- TPSA range: 169.5–227.7

Architecture counts:

| Architecture | n |
|---|---:|
| A_amide_carbonate | 30 |
| B_ester_carbonate | 34 |
| C_amide_ester | 24 |
| D_ester_ester | 18 |
| E_amide_carbamate | 71 |
| F_ester_carbamate | 30 |

## Predicted solubility (5-model Chemprop ensemble)

> The model is trained on AqSolDB small molecules. These conjugates are far outside the applicability domain. Use **relative ranking only**; absolute values are not reliable.

- Mean predicted logS: -5.25
- Median predicted logS: -5.40
- Range: -6.35 to -3.17
- Predicted logS ≥ -3: 0 / 207
- Predicted logS ≥ -4: 22 / 207
- Predicted logS ≥ -5: 68 / 207
- Ensemble std: mean 0.21, range 0.07–0.40

No candidate is predicted at 1 mg/mL (≈ logS -3 for MW ~800). This is expected for large, lipophilic conjugates and reflects the model's limitations; it does not mean the library is unusable. The ranking is for prioritization, not a solubility verdict.

## Top 20 by composite score

Composite = 0.30 solubility + 0.25 release + 0.15 TPSA + 0.10 low cLogP + 0.10 synthesizability + 0.10 low uncertainty (z-scored).

| ID | architecture | linker | pred_logS | pred_std | cLogP | TPSA | release_score | synth_score | composite_score | lactonization_risk | high_lipophilicity |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PILOT-0061 | B_ester_carbonate | OCCOCCOCCOCCOCCOCCO | -3.71 | 0.30 | 5.68 | 224.93 | 0.80 | 0.61 | 1.01 | True | False |
| PILOT-0026 | A_amide_carbonate | NCCOCCOCCOCCOCCOCCO | -3.24 | 0.32 | 5.25 | 227.73 | 0.60 | 0.61 | 0.90 | False | False |
| PILOT-0060 | B_ester_carbonate | OCCOCCOCCOCCOCCO | -4.18 | 0.29 | 5.66 | 215.70 | 0.80 | 0.62 | 0.82 | True | False |
| PILOT-0203 | F_ester_carbamate | NCCOCCOCCOCCOCCOCCO | -3.49 | 0.31 | 5.25 | 227.73 | 0.55 | 0.61 | 0.74 | True | False |
| PILOT-0025 | A_amide_carbonate | NCCOCCOCCOCCOCCO | -3.68 | 0.32 | 5.24 | 218.50 | 0.60 | 0.62 | 0.72 | False | False |
| PILOT-0059 | B_ester_carbonate | OCCOCCOCCOCCO | -4.68 | 0.27 | 5.65 | 206.47 | 0.80 | 0.63 | 0.65 | True | False |
| PILOT-0172 | E_amide_carbamate | NCCOCCOCCOCCOCCN | -3.17 | 0.27 | 4.89 | 226.50 | 0.35 | 0.61 | 0.60 | False | False |
| PILOT-0039 | B_ester_carbonate | OCC(O)C(O)CO | -5.11 | 0.21 | 4.32 | 219.24 | 0.80 | 0.59 | 0.59 | True | False |
| PILOT-0055 | B_ester_carbonate | OCCN1CCN(CCO)CC1 | -4.74 | 0.22 | 5.21 | 185.26 | 0.80 | 0.64 | 0.59 | True | False |
| PILOT-0033 | B_ester_carbonate | O=S(=O)(CCO)CCCO | -5.64 | 0.14 | 5.40 | 212.92 | 0.80 | 0.64 | 0.58 | True | False |
| PILOT-0036 | B_ester_carbonate | OCC(O)C(O)CO | -5.11 | 0.22 | 4.32 | 219.24 | 0.80 | 0.59 | 0.58 | True | False |
| PILOT-0032 | B_ester_carbonate | O=S(=O)(CCO)CCCO | -5.69 | 0.14 | 5.40 | 212.92 | 0.80 | 0.64 | 0.56 | True | False |
| PILOT-0202 | F_ester_carbamate | NCCOCCOCCOCCOCCO | -3.94 | 0.31 | 5.24 | 218.50 | 0.55 | 0.62 | 0.56 | True | False |
| PILOT-0038 | B_ester_carbonate | OCC(O)C(O)CO | -5.48 | 0.15 | 4.32 | 219.24 | 0.80 | 0.59 | 0.56 | True | False |
| PILOT-0158 | E_amide_carbamate | NCCCOCCOCCOCCOCCN | -3.23 | 0.27 | 5.28 | 226.50 | 0.35 | 0.60 | 0.55 | False | False |
| PILOT-0024 | A_amide_carbonate | NCCOCCOCCOCCO | -4.15 | 0.31 | 5.22 | 209.27 | 0.60 | 0.63 | 0.54 | False | False |
| PILOT-0157 | E_amide_carbamate | NCCCOCCOCCOCCOCCN | -3.23 | 0.28 | 5.28 | 226.50 | 0.35 | 0.61 | 0.54 | False | False |
| PILOT-0058 | B_ester_carbonate | OCCOCCOCCO | -5.21 | 0.21 | 5.63 | 197.24 | 0.80 | 0.64 | 0.51 | True | False |
| PILOT-0019 | A_amide_carbonate | NCCNCCO | -4.56 | 0.23 | 4.84 | 198.81 | 0.60 | 0.65 | 0.51 | False | False |
| PILOT-0034 | B_ester_carbonate | OCC(O)C(O)CO | -4.86 | 0.33 | 4.32 | 219.24 | 0.80 | 0.59 | 0.49 | True | False |

## Top 12 diverse selection

Selection: top 2 per architecture by composite score (12 total), sorted by composite.

| ID | architecture | linker | pred_logS | pred_std | cLogP | TPSA | release_score | synth_score | composite_score | lactonization_risk | high_lipophilicity |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PILOT-0061 | B_ester_carbonate | OCCOCCOCCOCCOCCOCCO | -3.71 | 0.30 | 5.68 | 224.93 | 0.80 | 0.61 | 1.01 | True | False |
| PILOT-0026 | A_amide_carbonate | NCCOCCOCCOCCOCCOCCO | -3.24 | 0.32 | 5.25 | 227.73 | 0.60 | 0.61 | 0.90 | False | False |
| PILOT-0060 | B_ester_carbonate | OCCOCCOCCOCCOCCO | -4.18 | 0.29 | 5.66 | 215.70 | 0.80 | 0.62 | 0.82 | True | False |
| PILOT-0203 | F_ester_carbamate | NCCOCCOCCOCCOCCOCCO | -3.49 | 0.31 | 5.25 | 227.73 | 0.55 | 0.61 | 0.74 | True | False |
| PILOT-0025 | A_amide_carbonate | NCCOCCOCCOCCOCCO | -3.68 | 0.32 | 5.24 | 218.50 | 0.60 | 0.62 | 0.72 | False | False |
| PILOT-0172 | E_amide_carbamate | NCCOCCOCCOCCOCCN | -3.17 | 0.27 | 4.89 | 226.50 | 0.35 | 0.61 | 0.60 | False | False |
| PILOT-0202 | F_ester_carbamate | NCCOCCOCCOCCOCCO | -3.94 | 0.31 | 5.24 | 218.50 | 0.55 | 0.62 | 0.56 | True | False |
| PILOT-0158 | E_amide_carbamate | NCCCOCCOCCOCCOCCN | -3.23 | 0.27 | 5.28 | 226.50 | 0.35 | 0.60 | 0.55 | False | False |
| PILOT-0104 | D_ester_ester | O=C(O)CS(=O)(=O)CCO | -5.52 | 0.10 | 4.40 | 203.69 | 0.65 | 0.65 | 0.48 | True | False |
| PILOT-0070 | C_amide_ester | NC(=O)CCC(N)C(=O)O | -5.17 | 0.13 | 4.19 | 215.44 | 0.45 | 0.63 | 0.29 | False | False |
| PILOT-0068 | C_amide_ester | NC(=O)CC(N)C(=O)O | -5.17 | 0.17 | 3.80 | 215.44 | 0.45 | 0.63 | 0.28 | False | False |
| PILOT-0091 | D_ester_ester | O=C(O)C(O)CO | -5.60 | 0.20 | 4.35 | 189.78 | 0.65 | 0.63 | 0.12 | True | False |

## Release-score heuristic

| Linkage | Score |
|---|---:|
| MSA-2 amide | 0.3 |
| MSA-2 ester | 0.7 |
| SN38 carbonate | 0.9 |
| SN38 ester | 0.6 |
| SN38 carbamate | 0.4 |

These are heuristics, not measured release rates. MSA-2 esters carry a lactonization risk; SN38 carbamates may be too stable.

## Observations

- Highest predicted solubility is concentrated in architecture E (amide + carbamate), but carbamate release is likely slow.
- Architecture B (ester + carbonate) has the best release score; its composite rank depends on the solubility penalty.
- MSA-2 ester architectures (B/D/F) carry lactonization risk; check chemically before synthesis.
- Several candidates have cLogP > 7; they are flagged and should be treated cautiously.
- Top composite candidates use long PEG spacers (4–6 EG units). This improves predicted solubility but raises MW and may reduce permeability; test a PEG-length series rather than a single long PEG.

## Recommended starting set (for chemistry review)

These are suggestions, not experimentally validated choices. Include a positive control and a PEG-length series.

- **Primary (no lactonization, carbonate release):** `PILOT-0026` — A, PEG6, pred logS -3.24, release 0.60.
- **Alternative (best release; lactonization risk):** `PILOT-0061` — B, PEG6, pred logS -3.71, release 0.80.
- **Alternative (highest predicted solubility; slow carbamate):** `PILOT-0172` — E, PEG6, pred logS -3.17, release 0.35.
- **PEG-length series:** A: `PILOT-0026` (PEG6), `PILOT-0025` (PEG5), `PILOT-0024` (PEG4); B: `PILOT-0061` (PEG6), `PILOT-0060` (PEG5), `PILOT-0059` (PEG4).
- **Short-linker positive controls:** `PILOT-0021` (A, ethanolamine; pred -5.55) or `PILOT-0018` (A, 3-aminopropanol); `PILOT-0056` (B, ethylene glycol; pred -5.95; lactonization risk) or `PILOT-0052` (B, 1,3-propanediol).
- **Different release chemistry:** `PILOT-0070` (C, amide+ester; pred -5.17, release 0.45) or `PILOT-0104` (D, ester+ester; pred -5.52, release 0.65).

## Caveats

- **Out-of-domain predictions:** no experimental solubility for conjugates yet.
- **Release scores are heuristic:** no measured hydrolysis/plasma stability.
- **Uncertainty is not calibrated:** ensemble std is a disagreement signal, not a confidence interval.
- **Synthesizability:** SAscore is a rough estimate; carbonate/carbamate steps need p-nitrophenyl carbonate/CDI chemistry, not phosgene.
- **No activity data:** assumes both parent drugs are released and retain activity.
- **Regioisomers:** linkers with multiple OH/NH sites can produce multiple distinct conjugates; they are retained as separate molecules and may share the same linker SMILES.

## Files

- `data/processed/pilot_conjugates.csv`
- `data/processed/pilot_conjugates.sdf`
- `results/predictions/pilot_conjugates_ensemble.csv`
- `results/metrics/pilot_ranking.csv`
- `results/metrics/pilot_top20_composite.csv`
- `results/metrics/pilot_top12_diverse.csv`
- `results/figures/pilot_predicted_solubility.png`
- `results/figures/pilot_property_space.png`
- `results/figures/pilot_pareto.png`
- `results/figures/pilot_uncertainty.png`
- `results/figures/pilot_architecture_counts.png`