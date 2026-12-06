# Literature/patent evidence table (v1)

> **Superseded by v2:** `reports/literature_evidence_v2_report.md` (200 rows, Tier A/B/C/P).
> This v1 file is kept for provenance; Tier A of v2 is exactly this table.

## What this is

A structured table of published conjugate/prodrug/linker-payload data relevant to
MSA-2–SN38 screening. It is an **evidence/prior table**, not a training set.

- Rows: **35**
- Sources: 18
- Hard numbers (full text): SAProsomes, Pt(IV)-MSA-2, Matsuda ACS Omega.
- Abstract/patent snippets: EZN-2208, US10016411, cathepsin B SN38, sacituzumab, MAC glucuronide.
- Qualitative: γ-butyrolactone, CN119219600, taxane-SN38, Kratz, mPEG-SN38.

## Key rules

| rule | evidence | confidence |
|---|---|---|
| PEG/hydrophilic linker improves aqueous solubility | EZN-2208 400–1000x; CL2A-SN-38 ≥50 mM; zovodotin 50 mM; Mal-PEG8 50 mM | high |
| ALogP alone is insufficient | deruxtecan ALogP 0.29 but insoluble; CL2A-SN-38 highly soluble | high |
| Ester linkers hydrolyze fast | SAProsomes k 24–199 ×10^-3 min^-1; ~90% in 30 min with esterase | high |
| Carbonate/carbamate more stable than ester | US10016411 10-OH carbamate t1/2 100–1000 h; CL2A ~79% at 24 h | medium |
| β-glucuronide linkers are plasma-stable | MAC glucuronide SN38 ~80% intact at 7 d; t1/2 ~81 d | medium |
| MSA-2 ester prodrugs are feasible but context-dependent | γ-butyrolactone and alkanolamine esters water-soluble; esterase-triggered | medium |
| No public whole-conjugate MSA-2–SN38 solubility data | searched Europe PMC/patents; only analog/linker-payload data | high |

## What is missing

- **No public whole-conjugate MSA-2–SN38 solubility/release dataset.**
- Most public data are linker–payload or single-warhead prodrugs, not the full dual conjugate.
- Assay conditions differ (pH, medium, temperature, esterase/plasma).
- Patent full texts were partly inaccessible (Google Patents blocked); patent rows are low/medium confidence.

## How to use it for initial screening

1. **Rule-based prior**: PEG/charged/hydrophilic linkers → solubility bonus; ester → faster release; carbonate/carbamate → slower; β-glucuronide → high plasma stability.
2. **Architecture ranking**: A (amide+carbonate) is the safest; B (ester+carbonate) releases faster but has MSA-2 lactonization risk; E (carbamate) is too stable.
3. **Do not train a deep model on these rows**: too few and too heterogeneous. Use as feature/prior/calibration.
4. **Literature evidence supports EXP-00615/PILOT-0026**: PEG/piperazine hydrophilic motifs; carbonate release.

## Candidate mapping

| Candidate | Architecture | Literature prior | Main risk |
|---|---|---|---|
| PILOT-0026 | A, PEG6 + carbonate | PEG improves solubility; carbonate stability supported | RotBonds 27; MW 976 |
| EXP-00615 | A, piperazine-PEG + carbonate | hydrophilic ring + PEG; carbonate supported | MW 1,014; permeability |
| MINI-0011 | A, piperazine + tertiary amide | compact hydrophilic motif | amide may be too stable |
| BEAM-000134 | A, 3 piperazines + sulfonamide | strong hydrophilic motif | MW 1,213; complex synthesis |
| B candidates | B, ester + carbonate | ester fast release | **MSA-2 ester lactonization** |
| E candidates | E, amide + carbamate | carbamate stable | **release too slow** |

**Bottom line for initial screening:** the literature prior supports the **A + PEG/piperazine + carbonate** space (PILOT-0026, EXP-00615, MINI-0011). B/E are less supported as first-line chemistry. No public data exists for the exact MSA-2–SN38 whole conjugate.

## Files

- `data/processed/literature_evidence_table.csv`
- `results/metrics/literature_rule_summary.csv`