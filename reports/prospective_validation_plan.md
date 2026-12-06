# Prospective validation plan: EXP-00615 vs PILOT-0026

**Goal:** test whether the AI-ranked candidate **EXP-00615** (A, piperazine-PEG linker) is at least as good as the literature-validated **PILOT-0026**, and whether the model's ranking has predictive value.

**Principle:** the model produces **hypotheses**; the wet lab produces **evidence**. The first batch is designed so that every compound answers a question.

---

## 1. Candidates and pre-registered predictions

| Role | ID | Architecture | Chemprop logS | 90% conformal interval* | Approx. point solubility** | XGBoost logS | Model disagreement |
|---|---|---|---:|---|---:|---:|---:|
| Positive control / safe candidate | **PILOT-0026** | A, PEG6, carbonate | **−3.24** | [−4.85, −1.63] | **0.56 mg/mL** | −4.12 | 0.87 |
| AI candidate (new chemistry) | **EXP-00615** | A, piperazine-PEG, carbonate | **−3.28** | [−4.89, −1.67] | **0.54 mg/mL** | −4.15 | 0.96 |
| Negative control | **PILOT-0021** | A, ethanolamine, short | **−5.55** | [−7.16, −3.94] | **0.0022 mg/mL** | −6.01 | 1.00 |
| Optional release check | **PILOT-0061** | B, PEG6, carbonate | −3.71 | [−5.32, −2.10] | 0.19 mg/mL | −4.36 | 0.67 |
| Optional PEG series | **PILOT-0025** | A, PEG5, carbonate | −3.68 | [−5.29, −2.07] | 0.20 mg/mL | −4.11 | 0.53 |

\* Conformal q = 1.61 log units, calibrated on AqSolDB (90% nominal, 91.2% test coverage). Conjugates are out of domain; the interval is **approximate**, not guaranteed.  
\** `mg/mL = 10^(logS) × MW`; point estimate, not a guarantee. Target range: 0.5–2 mg/mL.

**Pre-registered expectation:** PILOT-0026 ≈ EXP-00615 > PILOT-0021.  
The difference between PILOT-0026 and EXP-00615 (0.04 log units) is far inside the ±1.61 interval; they are **statistically tied** before experiment.

---

## 2. Hypotheses

| # | Hypothesis | Falsified if |
|---|---|---|
| H1 | Solubility order: PILOT-0026 ≈ EXP-00615 > PILOT-0021 | negative control is as soluble as the positives, or AI candidate is far worse |
| H2 | Both A candidates release MSA-2 and SN38; B releases faster | no parent drug detected, or lactone opened |
| H3 | Both A candidates activate STING and kill SN38-sensitive cells | positive control is inactive (chemistry/assay problem) |
| H4 | Measured solubility rank correlates with predicted rank | rank order reverses (descriptive with n=3–5) |

---

## 3. Assays

### 3.1 Solubility (primary)
- PBS pH 7.4, 25°C, 24 h, shaking.
- Centrifuge 20,000×g 30 min and/or 0.22 µm filter.
- HPLC-UV/MS quantification; n ≥ 3.
- DLS on the unfiltered sample to distinguish **molecular dissolution** from **colloidal dispersion**.
- Record DMSO ≤1% if used.

### 3.2 Release
- PBS pH 7.4 and human plasma, 37°C.
- LC-MS/MS at 0, 1, 4, 8, 24, 48 h.
- Identify free MSA-2 and SN38; confirm SN38 lactone intact.
- Report half-life and % released.

### 3.3 STING activation
- THP-1 ISG reporter or HEK-Blue IFN-β.
- EC50 relative to free MSA-2.
- Confirm MSA-2 core is released and active.

### 3.4 SN38 cytotoxicity
- Topo-I-sensitive cell line (e.g., HCT-116 or HT-29).
- IC50 relative to free SN38.
- Confirm SN38 10-OH carbonate releases active SN38.

### 3.5 Purity/stability
- NMR and LC-MS purity ≥95%.
- Plasma stability at 37°C.

---

## 4. Decision tree

```
Synthesize PILOT-0026, PILOT-0021, EXP-00615
        │
        ├─ Positive control fails solubility/release/activity
        │      → assay or linker chemistry is wrong; STOP and fix
        │        (do not judge the AI yet)
        │
        ├─ Negative control is not poorly soluble
        │      → assay is not discriminating; fix assay
        │
        ├─ Positive control works, EXP-00615 ≥ PILOT-0026
        │      → AI new chemistry (piperazine) validated;
        │        proceed to batch 2 (EI) and expand piperazine series
        │
        └─ Positive control works, EXP-00615 < PILOT-0026
               → AI's extra complexity did not buy solubility;
                 recalibrate; try EXP-00608 (model-consistent analog)
                 or expand chemistry (charged groups, self-immolative spacers)
```

---

## 5. Analysis plan

- **Primary endpoint:** measured molecular solubility (mg/mL) at 24 h.
- **Secondary:** % release at 24 h, STING EC50, SN38 IC50, plasma stability.
- **Rank correlation:** Spearman between predicted logS and measured logS.
  - n = 3–5: descriptive only; report the rank order.
  - n = 8–12: formal Spearman with 95% CI.
- **Calibration:** compare measured values with the conformal interval; report coverage.
- **Blinding:** code samples; the analyst measuring solubility/activity should not see the model predictions until data are locked.

---

## 6. What counts as validating the molecule

- **Molecularly dissolved** at ≥0.5 mg/mL in PBS pH 7.4 (filtered, DLS negative for aggregation).
- **Releases both parent drugs** in the expected time frame.
- **Released MSA-2 activates STING**; released SN38 kills cells.
- **Acceptable plasma stability and purity**.
- Only then is EXP-00615 (or PILOT-0026) a validated candidate.

## 7. What counts as validating the model

- Positive control > negative control on measured solubility.
- AI candidate ≥ positive control (or at least within the conformal interval).
- Positive rank correlation between predicted and measured values.
- If these hold, the model has **predictive value for prioritization**; if not, it is only a hypothesis generator and must be recalibrated.

---

## 8. Timeline

| Week | Task |
|---|---|
| 1 | Synthesize PILOT-0026, PILOT-0021, EXP-00615; purity/LC-MS |
| 2 | Solubility (PBS pH 7.4) + release (PBS/plasma) |
| 3 | STING reporter + SN38 cytotoxicity |
| 4 | Analysis; decide batch 2 (EI: EXP-00221 / EXP-00607 / EXP-00596) |

---

## 9. Files

- `results/metrics/calibration_batch_combined.csv`
- `results/metrics/combined_precision_top20.csv`
- `reports/combined_precision_comparison.md`
- `reports/test_set_performance.md`
