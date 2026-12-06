# Plan B handoff: experimental priority for the ultra-shrunk MSA-2–SN38 branched prodrugs

**Date:** 2026-12-04  
**Status:** computational handoff; **no wet-lab data**. These are synthesis/assay candidates, not proven drugs.

## 1. Selected candidates

From the 34-candidate ultra-shrunk library, four SN38 candidates are proposed for the first
experimental batch. They are **model-dependent, not multi-model convergent**; selection is
based on the best available mean percentile plus chemical diversity.

| ID | branch | MW | formula | cLogP | TPSA | RotBonds | SA | mean percentile |
|---|---|---:|---|---:|---:|---:|---:|---:|
| **USR-0020** | `NC(CO)C(O)CO` | 815.9 | C41H41N3O13S | 4.28 | 225.0 | 14 | 4.71 | **12.87%** |
| **USR-0021** | `NC(CO)C(O)CO` (regioisomer) | 815.9 | C41H41N3O13S | 4.28 | 225.0 | 14 | 4.73 | 13.60% |
| **USR-0026** | `NC(CO)CC(O)CO` | 829.9 | C42H43N3O13S | 4.67 | 225.0 | 15 | 4.74 | 17.28% |
| **USR-0022** | `NC(CO)C(O)CO` (regioisomer) | 815.9 | C41H41N3O13S | 4.28 | 225.0 | 14 | 4.72 | 17.28% |

All contain:

```text
MSA-2 — ester — branch — carbonate — SN38 (10-OH)
```

with the camptothecin 20-OH free.

## 2. Chemistry warning before synthesis

The branch has a **free primary amine** close to the MSA-2 ester. In USR-0020/0021/0022 the
ester is on a carbon β/γ to the amine; intramolecular lactamization (aminolysis of the ester)
can release MSA-2 prematurely and form a cyclic by-product. **USR-0026** has the amine one
carbon further away (γ-amino ester), so it is the safer lead.

Recommended fixes:

1. **Cap the free amine** with acetyl, succinyl, or a short PEG before or after assembly;
2. or use a branch where the amine is separated by ≥3 carbons from the ester;
3. or use a protected amine during synthesis and deprotect at the end.

A capped analog changes the properties and must be re-scored; it is a synthesis decision,
not a model decision.

## 3. Synthesis sketch (non-optimized)

1. **MSA-2 ester**: MSA-2 carboxylic acid + a selectively protected branch alcohol
   (EDC/DCC + DMAP, or acid chloride) → MSA-2 ester.
2. **SN38 carbonate**: SN38 10-OH + p-nitrophenyl chloroformate/CDI + a second branch
   alcohol → carbonate.
3. **Deprotect / cap** the amine.
4. Purify by reverse-phase HPLC; confirm by LC-MS (exact masses below).

Selective protection of the polyol branch is the main synthetic challenge; a building block
with orthogonal protecting groups (e.g., acetonide + Boc) is preferable.

## 4. LC-MS targets

| Analyte | Formula | Exact mass | [M+H]+ | [M−H]− |
|---|---|---:|---:|---:|
| MSA-2 | C14H14O5S | 294.0562 | **295.0635** | 293.0489 |
| SN38 | C22H20N2O5 | 392.1372 | **393.1445** | 391.1299 |

Candidate exact masses: USR-0020/0021/0022 **815.85**; USR-0026 **829.88**.

## 5. Assay plan (first batch)

### 5.1 Solubility

- PBS pH 7.4, 25 °C (and 37 °C if possible), 24 h shaking;
- filter 0.22 µm, quantify by HPLC-UV/MS;
- DLS on unfiltered sample to detect aggregates;
- DMSO ≤1%.

### 5.2 Release

- PBS pH 7.4, porcine liver esterase (0.1–1 U/mL), human plasma (diluted);
- time points 0, 1, 4, 8, 24, 48 h;
- quantify **free MSA-2** (295.06) and **free SN38** (393.14) by LC-MS/MS;
- report half-lives and % released.

### 5.3 STING activity

- THP-1 Dual or RAW-Lucia ISG reporter cells;
- IFN-β / ISG induction;
- compare to free MSA-2 (positive control) and vehicle;
- EC50 within ~10× of free MSA-2 is the go criterion.

### 5.4 Cytotoxicity

- SN38-sensitive tumor lines (HCT-116, HT-29);
- normal colon epithelial cells (or PBMC) for selectivity;
- IC50 after 72 h;
- compare free SN38.

### 5.5 Plasma stability

- human plasma, 37 °C, 0–48 h;
- LC-MS/MS for parent and released payloads.

## 6. Controls

- free MSA-2 (STING positive control);
- free SN38 (cytotoxicity positive control);
- physical mixture of MSA-2 + SN38 (non-covalent control);
- vehicle;
- a non-cleavable analog (if synthesizable) as negative control.

## 7. Go / no-go

**Go** if:

- both MSA-2 and SN38 are released in PBS/esterase/plasma;
- MSA-2 release product activates STING within ~10× free MSA-2;
- SN38 release product retains cytotoxicity;
- plasma stability is sufficient (no complete release within minutes).

**No-go** if:

- the free amine causes rapid lactamization/premature release;
- MSA-2 is not released or is inactive after release;
- SN38 is not released or loses activity;
- solubility is inadequate for dosing.

## 8. Honest limitations

- No experimental data yet; all rankings are model-based.
- The four candidates are not multi-model convergent; they are the best available
  model-dependent starting points.
- The free-amine lactamization risk is real and must be addressed before synthesis.
- FTO (freedom-to-operate) around broad STING-agonist/topo-I conjugate patents is unresolved.

## Files

- `results/predictions/planB_candidates.csv`
- `results/predictions/ultrashrunk_ranked.csv`
- `reports/ULTRASHRUNK_LIBRARY.md`
- `reports/ULTRASHRUNK_RANKING.md`
