# Pre-registration: Round-2 search for multi-model convergent candidates

**Date:** 2026-12-04  
**Status:** written before CAMV/MOSAIC scoring of the 94k pool. Chemprop/XGBoost/KRR scores on the pool already exist from the stress test; no Round-2 ranking has been inspected.

## Goal

The Round-1 shortlist (PILOT-0026 / EXP-00615 / EXP-00608) failed the pre-registered 94k stress test: an independent KRR did not confirm it, and equal-weight rank-average was ~top 16–17%. This is a **new search**（重新搜索）, not a re-ranking of the same three:

> In the 94,783-conjugate pool, find candidates that are simultaneously
> (a) top-ranked by multiple independent solubility models,
> (b) compatible with the chemistry requirement (MSA-2 amide + SN38 carbonate + hydrophilic linker),
> (c) acceptable on release / stability / synthesis.

If better convergent candidates exist, they replace the Round-1 trio as the Round-2 shortlist. If none exist, the honest conclusion is that the trio is not uniquely supported.

## Pool and filters

- Pool: `data/processed/large_conjugates.csv` — 94,783 unique 2-fragment conjugates.
- Architecture: **A only** (`msa2_linkage == amide`, `sn38_linkage == carbonate`) — the hydrophilic cleavable-linker design with no MSA-2 lactonization.
- First-batch chemistry/developability filter (same as Round 1):
  - `release_score >= 0.50` (A gives 0.60 by the fixed heuristic);
  - `synth_score >= 0.40`; `MW <= 1050`; `cLogP <= 7.5`; `TPSA >= 170`;
  - `HBD <= 6`; `HBA <= 22`; `RotBonds <= 30`.
- Expected pass: ~3,709 (computed from the large library before registration).

**Data-repair note added before any Round-2 result was seen:** `large_conjugates.csv` has
`SAscore = NaN` for all rows and `synth_score` constant at 0.5 (the builder's sascorer
import failed). Therefore exact RDKit SAscore is recomputed for the A pool, and
`synth_true = (10 − SAscore)/9` is used for the `synth >= 0.40` filter. This is a repair
of a known data defect, not a candidate-driven choice.

## Models (fixed)

Primary (4):
1. **Chemprop 5-model ensemble** — existing scores on 94k.
2. **XGBoost on 30 RDKit descriptors** — existing scores on 94k.
3. **CAMV+distill** — `models/camv/full_ssl_distill_w02.pt` (multi-view GNN; Round-1 external LP-water AUC 0.958).
4. **MOSAIC-Net solubility head** — `models/mosaic_seed0.pt` (four-objective model; Round-1 AqSolDB test RMSE 1.004).

Sensitivity (not in the primary convergence count):
5. **KRR (Morgan + RBF kernel)** — test RMSE 1.545, markedly weaker; reported separately.

## Convergence criteria (fixed)

Within the filtered A pool (n≈3,709):

- **Primary convergence（主收敛）**: a candidate is in the **top 1%** (≈37 candidates) under **at least 3 of the 4 primary models**.
- **Secondary convergence（次收敛）**: top 5% under at least 3 of 4.
- **KRR sensitivity**: report whether each convergent candidate is top 10% under KRR.

## Multi-objective gates (fixed)

In addition to the chemistry filter:

- MOSAIC stability probability ≥ 0.5;
- exact RDKit SAscore ≤ 5.0;
- MOSAIC release expected speed ≥ 0.5 (same as the rule gate).
  - Numeric note added before any Round-2 result was seen: for A candidates the MOSAIC
    expected-speed output saturates at ~0.499998, so a **1e-3 tolerance** is applied
    (`≥ 0.499`); this is equivalent to requiring the medium-or-faster release class and
    does not change the intended gate.

Candidates are ranked by **mean percentile across the 4 primary models**; ties broken by MOSAIC balanced preference score (weights 0.4 solubility / 0.2 release / 0.2 stability / 0.2 synthesis, exact SAscore axis).

## Outputs and decision rule

- Top 20 convergent candidates table with per-model percentiles, MOSAIC objectives, exact SAscore, MW/RotBonds.
- Compare directly with PILOT-0026 / EXP-00615 / EXP-00608 (their per-model percentiles in the same pool).
- **A Round-2 shortlist（第二轮候选清单）** is the top 10 convergent candidates after gates, but they are model-nominated only; no wet-lab claim.
- If fewer than 10 candidates pass, report the number and do not relax the criteria post hoc.

## What will not happen

- No changing models, thresholds, gates or weights after seeing CAMV/MOSAIC scores.
- No adding candidate labels to training.
- No claiming experimental validation.
