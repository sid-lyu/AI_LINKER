# 10^9 beam search: candidate comparison and what it found

**Run:** 104 fragments × 4 linker positions × 5 classes × 6 architectures = **3.51×10^9** theoretical space.  
**Non-enumerated:** 780k partial linkers evaluated, 2,500 final linkers, **4,993 full conjugates**, 2,000 Chemprop-scored. Runtime **121 s**.  
**Important:** the beam search does **not** materialize the 10^9 space; it only assembles the beam linkers.

---

## 1. Headline: new A candidates beat PILOT-0026 on both models

| ID | Architecture | Chemprop logS | XGBoost logS | ESOL | MW | cLogP | TPSA | RotBonds | Lactonization risk |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **BEAM-000134** | **A** (amide + carbonate) | **−2.62** | **−3.59** | −8.41 | 1,213.5 | 3.63 | 238.4 | 22 | **No** |
| BEAM-002023 | A | −3.04 | −3.44 | −8.63 | 1,221.5 | 4.20 | 266.1 | 25 | No |
| BEAM-002155 | A | −3.06 | −3.44 | −8.63 | 1,221.5 | 4.20 | 266.1 | 25 | No |
| BEAM-002020 | A | −3.06 | −3.44 | −8.63 | 1,221.5 | 4.20 | 266.1 | 25 | No |
| BEAM-001490 | A | −3.08 | −3.89 | −8.64 | 1,250.5 | 4.05 | 269.3 | 26 | No |
| **PILOT-0026** (reference) | A | −3.24 | −4.12 | −7.69 | 976.1 | 5.25 | 227.7 | 27 | No |
| **EXP-00615** (reference) | A | −3.28 | −4.15 | −8.03 | 1,014.2 | 5.23 | 215.8 | 25 | No |

**Reading:**

- **BEAM-000134** is better than PILOT-0026 on **both Chemprop (−2.62 vs −3.24) and XGBoost (−3.59 vs −4.12)**; it is A architecture (no MSA-2 ester lactonization).
- BEAM-002023 / 002155 / 002020 are also better on both models, with Chemprop ≈ −3.04.
- **But** they are much larger (MW 1,213–1,250 vs 976) and much more polar (TPSA 238–269 vs 228), with complex piperazine/sulfonamide linkers. They are **second-round candidates**, not drop-in replacements for PILOT-0026 in the first batch.

**Why the strict A table was empty:** the first-batch filter requires MW ≤1100; the 4-fragment A candidates are 1,213–1,352. They fail the conservative size filter, not the chemistry filter.

---

## 2. Top B candidates: better predicted solubility, but lactonization risk

| ID | Architecture | Chemprop logS | XGBoost logS | ESOL | MW | TPSA | RotBonds | Lactonization risk |
|---|---|---:|---:|---:|---:|---:|---:|---|
| BEAM-000767 | B (ester + carbonate) | **−2.66** | −3.83 | −8.69 | 1,214.5 | 235.6 | 22 | **Yes** |
| BEAM-002361 | B | −3.13 | −3.54 | −8.92 | 1,251.5 | 266.5 | 26 | **Yes** |
| BEAM-002463 | B | −3.20 | −3.54 | −8.92 | 1,251.5 | 266.5 | 26 | **Yes** |
| PILOT-0026 | A | −3.24 | −4.12 | −7.69 | 976.1 | 227.7 | 27 | No |

The B candidates also beat PILOT-0026 on both models, but **B uses an MSA-2 ester**, which carries the γ-keto acid lactonization risk. They are not first-batch candidates.

---

## 3. What the 10^9 search actually found

1. **The scale-up works**: a 3.51×10^9 space was searched in 121 s, with only 4,993 full conjugates assembled and 2,000 Chemprop-scored.
2. **The larger space found better predicted candidates**: BEAM-000134 and BEAM-002023 beat PILOT-0026 on both Chemprop and XGBoost.
3. **The trade-off is size/polarity/complexity**: the new A candidates are MW 1,213–1,250 and TPSA 238–269, with complex linkers. They may be less permeable and harder to synthesize.
4. **The first batch should still be PILOT-0026 + controls**: the safe, literature-validated chemistry. The new A candidates belong to the second round, after the assay/chemistry is validated.
5. **If the user wants to test one new A candidate early**, BEAM-000134 is the most interesting (no lactonization, better on both models), but its synthesis must be reviewed first.

---

## 4. What this does and does not prove

**Proves:**

- The non-enumerated beam search can explore a 10^9 space cheaply.
- The larger space contains candidates with better predicted solubility than the pilot library.
- The Chemprop/XGBoost consensus can identify robust A candidates (BEAM-000134).

**Does not prove:**

- That BEAM-000134 is experimentally better; it is a prediction.
- That MW 1,213 is acceptable for permeability/efficacy; needs testing.
- That the complex linker is synthesizable; needs chemistry review.
- That the beam search found the global optimum; it is a heuristic.

---

## 5. Recommended next steps

1. **First batch (unchanged):** PILOT-0026 (positive control), PILOT-0021 (negative control), EXP-00615 (AI new chemistry). Measure solubility/release/STING/cytotoxicity.
2. **Chemistry review of BEAM-000134 / BEAM-002023:** check building blocks, route, and whether the MW/TPSA can be reduced by shortening the linker while keeping the polar groups.
3. **Second round:** if the first batch validates the assay/chemistry, test BEAM-000134 (A, no lactonization) against PILOT-0026.
4. **Refine the beam search:** add a stronger MW/length penalty or a 3-fragment polar-linker design to find A candidates with MW ≤1100 and similar predicted solubility.
5. **B candidates:** do not pursue until the MSA-2 ester lactonization risk is addressed (e.g., steric hindrance, alternative attachment).

---

## 6. Files

- `data/processed/beam_linkers.csv` — 2,500 beam linkers
- `data/processed/beam_conjugates.csv` — 4,993 full conjugates
- `data/processed/beam_shortlist.csv` — 2,000 Chemprop-scored
- `results/predictions/beam_conjugates_chemprop.csv`
- `results/metrics/beam_search_top100.csv`
- `results/metrics/beam_search_top100_with_xgb_esol.csv` — with XGBoost/ESOL
- `results/metrics/beam_search_top20_strict.csv` — empty (strict A filter)
- `scripts/22_beam_search_billion.py`
- `reports/beam_search_billion.md`
