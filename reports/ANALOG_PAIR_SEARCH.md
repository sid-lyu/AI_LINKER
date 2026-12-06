# Analog-pair search: MSA-2-like × SN38-like in one molecule

**Date:** 2026-12-04  
**Strategy:** relax from exact MSA-2 / SN38 to their closest analog classes, ask whether any public molecule contains one of each, then analyze the linker of the closest prior art.

## 1. Analog classes

### MSA-2-like（MSA-2 类似物）

- PubChem fast-substructure with the MSA-2 core `COc1cc2cc(C(=O)[#6])sc2cc1OC`: **2,179 compounds**.
- This is the benzothiophene-2-carbonyl STING-agonist class; it preserves the MSA-2 attachment handle (the carboxyl-derived carbonyl).
- Functional neighbors checked separately: SR-717 (52 analogs), DMXAA (144 analogs), diABZI (full-structure query returned 0, unreliable because of size/stereo).

### SN38-like（SN38 类似物）

- PubChem fast-substructure with camptothecin (CID 24360): **36,162 compounds**.
- This includes camptothecin, 10-hydroxycamptothecin/SN-38, irinotecan, topotecan and most camptothecin derivatives; it is broader than the exact SN38 core (7,002).

## 2. Intersection: does one molecule contain both?

| MSA-2-like / STING class | SN38-like / camptothecin class | Compounds containing both |
|---|---|---:|
| MSA-2 core (2,179) | camptothecin core (36,162) | **0** |
| SR-717 analogs (52) | camptothecin core | **0** |
| DMXAA analogs (144) | camptothecin core | **0** |
| Exact MSA-2 core | exact SN38 core (7,002) | **0** |

No small molecule in PubChem contains a benzothiophene MSA-2-like STING agonist and a camptothecin-like payload in the same structure.

## 3. Closest prior art: same molecule, but not a small-molecule dual prodrug

The closest “same molecule” example is an **antibody–drug conjugate (ADC)**:

- **WO2025250831A1** (Astellas Pharma, published 2025-12-04): anti-TROP2 ADC carrying a **STING agonist** and a topoisomerase-I payload; the payload list explicitly includes **SN-38**, camptothecin, irinotecan, topotecan and exatecan.
- The STING agonist is a small-molecule Formula (S-I)/(S-II) — **not MSA-2** — and the two payloads are attached to the antibody through **two separate linker arms**, not directly to each other.
- Linker chemistry disclosed: protease-cleavable peptides (Val/Ala/Gly units), PEG spacers (mPEG, ~10–20 EG), pH/enzyme-cleavable or non-cleavable options; reactive linkers for antibody attachment (maleimide/click).
- Other prior art: quaternary-ammonium-linked STING agonist ADCs (2025 paper) — again antibody conjugates.

**Implication:** the concept “STING agonist + SN38 in one molecule” exists in ADC patents, but the **direct small-molecule dual prodrug** remains unoccupied.

## 4. Linker analysis for a direct MSA-2-like–SN38-like prodrug

### MSA-2 side

- Handle: carboxylic acid.
- Options:
  - **amide** — stable, avoids MSA-2 lactonization; used in the project’s A architecture and in T26/H62 MSA-2 prodrugs;
  - **ester** — labile, but MSA-2 ester carries lactonization risk (γ-keto ester);
  - **Pt(IV) ester** — a known dual-prodrug strategy, but payload is Pt, not SN38.
- Best default: **amide**.

### SN38 side

- Handle: 10-OH.
- Options:
  - **carbonate** — moderate hydrolysis, clinically precedented (CL2A-SN38, sacituzumab govitecan);
  - **ester** — faster, but plasma esterase liability;
  - **carbamate** — too slow in the project’s rules.
- Best default: **carbonate**.

### Dual-release problem

A single linear linker with two cleavable bonds can release one payload while leaving the other attached. For a true dual prodrug you need either:

1. **Two independent cleavable arms** from a branch point (e.g., a central PEG/piperazine with an amide arm to MSA-2 and a carbonate arm to SN38); or
2. **A self-immolative cascade** that releases both after one trigger; or
3. **Two different triggers** (e.g., esterase for SN38 carbonate, intracellular amidease for MSA-2 amide) — but this is harder to control.

The ADC patent solves this by attaching each payload to a different linker arm on the antibody; a small molecule needs a **branched linker** to mimic that geometry.

### Minimal design hypothesis

```text
MSA-2—C(=O)—NH—CH2CH2—(OCH2CH2)n—N(piperazine)—CH2CH2—O—C(=O)—O—SN38
```

- amide at MSA-2, carbonate at SN38;
- PEG/piperazine branch for hydrophilicity;
- n = 2–4 to keep MW < 1,100 and RotBonds < 30;
- exact SAscore ≤ 5;
- one branch point to allow independent release.

## 5. What this means for the project

- **No direct analog pair exists in public data**; the closest prior art is an ADC, not a small molecule.
- The ADC patent validates the **concept** (STING agonist + SN38 in one molecule) but does **not** give a direct payload–payload linker.
- The small-molecule dual prodrug is still a genuine design hypothesis; the linker should be **branched**, not a simple linear chain, if independent release is required.
- Next step: enumerate a small library of **branched linkers** with MSA-2-like and SN38-like handles, score with the existing models, and prioritize 3–5 for synthesis/FTO review.

## Sources

- PubChem MSA-2: https://pubchem.ncbi.nlm.nih.gov/compound/23035251
- PubChem camptothecin: https://pubchem.ncbi.nlm.nih.gov/compound/24360
- PubChem SN-38: https://pubchem.ncbi.nlm.nih.gov/compound/104842
- WO2025250831A1 (Astellas STING agonist ISAC): https://eureka.patsnap.com/patent/WO2025250831A1
- Prolynx SN-38 conjugates: https://patents.google.com/patent/WO2015051307A1
- JACS Au 2026 Pt(IV)–MSA-2 dual prodrug: https://pubs.acs.org/doi/10.1021/jacsau.6c00442
- Co-delivery SN38 + SR717 (J. Controlled Release 2025): https://www.sciencedirect.com/science/article/abs/pii/S0168365925007400
