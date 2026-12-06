# Branched dual-prodrug enumeration pilot

**Date:** 2026-12-04  
**Goal:** test whether a 10⁶-scale branched MSA-2-like × camptothecin-like library is chemically/materially feasible before building the full funnel.

## Schema

```text
MSA-2-like acid --amide--> amino-acid spacer --amide--> branch amine
branch OH --carbonate--> camptothecin-like phenol
remaining branch OH --ether--> PEG bromide
```

- 20 MSA-2-like acids (PubChem benzothiophene analogs with free COOH)
- 20 camptothecin-like phenols (PubChem camptothecin analogs with free 10-OH)
- 10 amino-acid spacers, 10 branch amino-polyols, 10 PEG bromides
- Theoretical base combinations: 20 × 20 × 10 × 10 × 10 = **400,000**
- With regioisomers (multiple branch OH sites): higher, but not materialized.

## Pilot result

- Reaction products attempted: **283,370**
- Valid, unique, single-fragment, core-retaining, MW 700–1300: **200** (the run stopped at 200)
- Observed yield before the cap: **<0.1%**
- Valid MW: mean 1,125, range 943–1,268

## Interpretation

1. **10⁶ valid drug-like branched conjugates are not reachable with this schema.** The dual payload already weighs ~700 Da; adding an amino-acid spacer, a branch and PEG pushes most products over 1,300 Da.
2. The theoretical 10⁸ space is dominated by **invalid/too-large** structures; the developable space is likely **10⁴–10⁵**, not 10⁸.
3. To increase valid yield:
   - remove the amino-acid spacer (direct MSA-2 amide to branch);
   - use shorter PEG (1–2 EG) or no PEG arm;
   - use smaller payload analogs;
   - allow MW up to ~1,400 only for a second tier.
4. This is a key negative result for the “enumerate 10⁸” plan: **scale is not the bottleneck; drug-like size is.**

## Focused follow-up (cleavable MSA-2 ester arm)

After the low-yield amino-acid-spacer pilot, a focused schema was tested:

```text
MSA-2-COOH --ester--> HO-PEG-COOH --amide--> branch NH2
branch OH --carbonate--> camptothecin-like phenol
remaining branch OH --ether--> PEG bromide
```

- 10 PEG diacids × 10 branches × 10 camptothecin-like phenols × 10 PEG bromides;
- **87,000 reaction products attempted → 27,640 valid unique** (≈32% yield), MW 1,028–1,400;
- With an injectable branched-prodrug window (MW ≤1,400, cLogP ≤7.5, TPSA ≥170,
  HBD ≤6, HBA ≤26, RotBonds ≤40, SA ≤6.0): **15,428** candidates.
- The MSA-2 carboxyl is a **cleavable ester**, not a stable amide; release to free MSA-2
  must be measured experimentally.

Files: `data/processed/focused_branched_library.csv`,
`data/processed/focused_branched_filtered.csv`, `scripts/64_focused_branched_enum.py`.

