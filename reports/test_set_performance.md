# Test-set performance (AqSolDB, scaffold-disjoint)

## Split

- **Train:** 8,095; **valid:** 935; **test:** 950.
- Split: Murcko scaffold split (seed 735); **zero scaffold/InChIKey overlap** between train/valid/test.
- Test set is **small molecules** from AqSolDB, not conjugates.

## Metrics

| model | n | rmse (95% CI) | mae | r2 | Spearman (95% CI) |
|---|---|---|---|---|---|
| Mean baseline | 950 | 2.315 (2.218–2.399) | 1.883 | -0.000 | nan (nan–nan) |
| RandomForest (30 descriptors) | 950 | 1.160 (1.079–1.234) | 0.828 | 0.749 | 0.879 (0.857–0.897) |
| XGBoost (30 descriptors) | 950 | 1.090 (1.018–1.157) | 0.776 | 0.778 | 0.893 (0.875–0.908) |
| ChemBERTa-2 fine-tuned | 950 | 1.335 (1.222–1.450) | 0.909 | 0.668 | 0.831 (0.796–0.859) |
| Chemprop ensemble (5 D-MPNN) | 950 | 1.006 (0.926–1.085) | 0.698 | 0.811 | 0.903 (0.885–0.920) |
| Consensus: 0.5 Chemprop + 0.5 XGBoost | 950 | 0.977 (0.904–1.043) | 0.693 | 0.822 | 0.915 (0.899–0.928) |
| Consensus: 0.70 Chemprop + 0.25 XGBoost + 0.05 ESOL | 950 | 0.975 (0.899–1.048) | 0.689 | 0.823 | 0.914 (0.897–0.928) |
| ESOL (Delaney formula; not trained) | 950 | 2.002 (1.741–2.291) | 1.300 | 0.252 | 0.777 (0.740–0.810) |

Notes:

- RMSE/MAE in log10 mol/L. Lower is better.
- R² and Spearman measure point accuracy and rank correlation.
- 95% CI from 1,000 bootstrap resamples of the test set.
- ESOL is a published linear formula, **not trained**; it is included as an orthogonal baseline.

## What this proves

- On AqSolDB-like small molecules, the Chemprop ensemble is a reasonable predictor: **RMSE 1.01, R² 0.81, Spearman 0.90** on held-out scaffolds.
- The Chemprop + XGBoost consensus improves over either alone: **RMSE 0.98, R² 0.82, Spearman 0.92**.
- The models are not overfitting: train RMSE is lower, test metrics are stable, and the split is scaffold-disjoint.

## What this does NOT prove

- It does **not** prove that the conjugate predictions are correct.
- The conjugates (MW 768–1,021) are far outside AqSolDB (MW median 222; p95 495; only 1.9% > 700).
- The conjugate library has **0% Morgan Tanimoto > 0.3** to the AqSolDB training set.
- The 90% split-conformal interval on AqSolDB is already **±1.61 log units**; on conjugates it is wider and not formally guaranteed.
- Therefore, the conjugate rankings are **prioritization hypotheses**, not validated predictions.

## How to validate the result molecule (EXP-00615)

### A. In silico, before synthesis

1. **Multi-model agreement:** Chemprop −3.28, XGBoost −4.15, ESOL −8.03; disagreement 0.96. This is a **yellow flag**: the high rank comes from Chemprop + low ensemble std, not from XGBoost.
2. **Applicability domain:** max Tanimoto to the pilot library = 0.89; close to prior conjugate chemistry.
3. **Mechanism:** architecture A (MSA-2 amide + SN38 10-OH carbonate); SN38 20-OH lactone preserved; MSA-2 core intact; no MSA-2 ester lactonization.
4. **Release:** amide at MSA-2 COOH + carbonate at SN38 10-OH; literature precedent, but must be measured.
5. **Synthesis:** piperazine-PEG linker; check building-block availability and route; SAscore 0.60.
6. **Physchem:** MW 1,014; cLogP 5.23; TPSA 215.8; HBD 2; HBA 18; RotBonds 25. High MW, but polar; piperazine may protonate at pH 7.4.

### B. Experimental, the only ground truth

Run a **3-compound calibration batch** first:

| Role | ID | Expected |
|---|---|---|
| Positive control | PILOT-0026 | soluble, releases MSA-2/SN38, active |
| Negative control | PILOT-0021 | poorly soluble |
| AI candidate | EXP-00615 | ≥ PILOT-0026 if the piperazine design works |

Assays:

- **Solubility:** PBS pH 7.4, 25°C, 24 h, 0.22 µm filter, HPLC-UV/MS; DLS for aggregation.
- **Release:** PBS/plasma, LC-MS/MS; identify MSA-2 and SN38; half-life.
- **STING:** THP-1 ISG or HEK-Blue IFN-β reporter.
- **SN38 activity:** cytotoxicity in a topo-I-sensitive cell line (e.g., HCT-116).
- **Purity/stability:** NMR, LC-MS.

### C. Pre-registered decision rule

1. If PILOT-0026 fails solubility/release/activity, the **assay or linker chemistry** is wrong; stop and fix it before judging the AI.
2. If PILOT-0021 is not poorly soluble, the assay is not discriminating.
3. If EXP-00615 ≥ PILOT-0026 on measured solubility and release, the piperazine design is validated; proceed to the next round.
4. If EXP-00615 < PILOT-0026, the AI's extra complexity did not buy solubility; recalibrate before synthesizing more.
5. With 3–5 compounds, report Spearman descriptively; with 8–12, test rank correlation formally.

### D. What would count as validating the molecule

- Molecularly dissolved at ≥0.5 mg/mL in PBS pH 7.4 (filtered, not just dispersed).
- Releases both parent drugs in the expected time frame.
- Released MSA-2 activates STING; released SN38 kills cells.
- Acceptable plasma stability and synthesis purity.

## Files

- `results/metrics/test_set_model_comparison.csv`
- `results/figures/test_set_parity_all.png`
- `reports/test_set_performance.md`