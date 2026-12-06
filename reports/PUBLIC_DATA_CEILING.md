# Public data ceiling for MSA-2–SN38 conjugates（公开数据上限）

**Date:** 2026-12-04  
**Question:** Is there any public library or database containing whole MSA-2–SN38 conjugates with solubility/release/stability data?

## Bottom line

**No.** Across PubChem, ChEMBL, Europe PMC and patent searches, there is **no covalent MSA-2–SN38 dual prodrug** with experimental data. The public record contains:

- MSA-2 itself and MSA-2 analogs;
- MSA-2 conjugates with **other** payloads (Pt(IV), JHU083, EA6, albumin, etc.);
- SN-38 conjugates/prodrugs (irinotecan, CL2A-SN38, Prolynx slow-release, peptidic conjugates);
- broad patent genera claiming STING agonist + topoisomerase-I payload conjugates, but no specific MSA-2–SN38 example or data.

Therefore the 94,783-conjugate library is **not a re-discovery of a public library**; it is a project-defined virtual enumeration. No public experimental labels exist for the whole conjugate.

## 1. PubChem

| Query | Result |
|---|---|
| MSA-2 name lookup | **CID 23035251** (4-(5,6-dimethoxybenzo[b]thiophen-2-yl)-4-oxobutanoic acid) |
| SN-38 name lookup | **CID 104842** |
| PubChem fast-substructure, MSA-2 core | **2,179 CIDs** |
| PubChem fast-substructure, SN38 core | **7,002 CIDs** |
| Compounds containing **both** cores (checked both directions) | **0** |
| Entrez `MSA-2 SN38` (pccompound) | **0** |
| Entrez `MSA-2 conjugate` (pccompound) | **0** |

The zero intersection is the strongest single piece of evidence: even catching every camptothecin and every MSA-2 analog separately, PubChem has no molecule that contains both.

## 2. ChEMBL

| Query | Result |
|---|---|
| `MSA2` | 1 molecule; neither core pair |
| `SN-38` | 10,000 hits (API cap); first 1,000 SMILES checked, **0** contain both cores |
| exact MSA-2 structure (flexmatch) | 1 molecule (the parent), no conjugate |

ChEMBL is bioactivity-focused and much smaller than PubChem, so this is consistent with the PubChem result.

## 3. Literature (Europe PMC)

| Query | Hit count |
|---|---:|
| `"MSA-2"` | 1,972 |
| `"MSA-2" AND ("SN-38" OR "SN38")` | 40 |
| `"MSA-2" AND conjugate` | 175 |
| `"MSA-2" AND prodrug` | 115 |

The 40 co-mentions are **reviews and separate-topic papers** (STING nanomedicine, ADC reviews, sacituzumab govitecan, etc.), not a covalent MSA-2–SN38 conjugate. Representative MSA-2 prodrug work:

- **γ-butyrolactone derivatives of MSA-2 are STING prodrugs** (2024);
- **Pt(IV)-esterified MSA-2 dual prodrug conjugates** (JACS Au 2026);
- **T26** (JHU083–MSA-2 amide prodrug) and **H62** (EA6–MSA-2 cathepsin-B linker);
- albumin-targeted oxaliplatin(IV) prodrugs bearing STING agonists (2025).

None uses SN-38.

## 4. Patents

No patent or publication was retrieved that directly combines MSA-2 with SN-38 in one conjugate. Closest patent prior art:

- **WO2025250831A1** — STING agonist immunostimulatory antibody–drug conjugates; claims a topoisomerase-I payload (including SN-38) plus a STING agonist (diABZI-type). Broad genus, no MSA-2–SN38 example.
- **JP2026503087A** — linkers/drug-linkers/conjugates with camptothecins and immunomodulators (STING/TLR/RIG-I).
- **US20260078219A1 / US20260053943** — nano-ADC compositions listing SN-38 and STING agonists including MSA-2 as combinable payloads.
- **Prolynx WO2015051307A1 / EP3052101B1** — slow-release SN-38 conjugates (no MSA-2).
- **Immunomedics WO2017004144 / EP3316885** — CL2A–SN-38 antibody conjugates (no MSA-2).

**Implication:** the specific molecule may be novel, but broad genus claims around “STING agonist + topoisomerase-I payload” create a **freedom-to-operate（自由实施）risk** that must be checked by a patent professional. This is not legal advice.

## 5. What public data do exist (and can be used)

- **MSA-2 parent**: CID 23035251; AqSolDB may contain it or analogs; use for prior.
- **SN-38 parent and prodrugs**: irinotecan, SN38-G, CL2A-SN38, Prolynx conjugates; benchmark v2 already includes 7 SN38 prodrugs.
- **Linker–payload (LP) data**: 13 intact ADC LPs in benchmark v2.
- **MSA-2 conjugate papers**: Pt(IV), T26, H62, γ-butyrolactone — useful chemistry prior, but no SN38 and usually no solubility/release numbers.

## 6. Consequence for the project

1. **No public labels** for the whole MSA-2–SN38 conjugate: solubility/release/stability must remain model-based prioritization, not validated prediction.
2. **No public library** to download: the 94,783 structures are a design-space enumeration, not a vendor catalog.
3. **Novelty is plausible**, but the patent genus risk is real and separate from the science.
4. The next legitimate step is **building-block sourcing**: replace hand-curated fragments with vendor building blocks (Enamine/ZINC), so candidates are at least synthesizable/purchasable, while accepting that labels remain absent.

## Sources

- PubChem MSA-2: https://pubchem.ncbi.nlm.nih.gov/compound/23035251
- PubChem SN-38: https://pubchem.ncbi.nlm.nih.gov/compound/104842
- Europe PMC search: https://europepmc.org/search?query=%22MSA-2%22%20AND%20%28%22SN-38%22%20OR%20%22SN38%22%29
- JACS Au 2026 Pt(IV)–MSA-2 dual prodrug: https://pubs.acs.org/doi/10.1021/jacsau.6c00442
- Prolynx SN-38 conjugates: https://patents.google.com/patent/WO2015051307A1
- WO2025250831A1 (STING agonist ISAC): https://eureka.patsnap.com/patent/WO2025250831A1
- Co-delivery SN38 + SR717 (J. Controlled Release 2025): https://www.sciencedirect.com/science/article/abs/pii/S0168365925007400
