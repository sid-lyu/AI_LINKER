# Merged solubility dataset report

**Merged unique compounds:** 22901 (deduplicated by InChIKey)
**MW:** median 274.4, p95 550.7, max 1492.9
**logS:** median -3.17, range -12.00 to 2.14
**MW > 500:** 7.1%; **MW > 700:** 2.2%

## Source summary (before deduplication)

| source | rows | unique_inchikey | mw_median | mw_p95 | logS_median | logS_min | logS_max |
|---|---|---|---|---|---|---|---|
| ASAP_KSOL | 477 | 418 | 410.85 | 556.05 | -3.48 | -5.70 | -3.40 |
| AqSolDB | 9604 | 9604 | 230.38 | 545.53 | -2.62 | -12.00 | 2.14 |
| BigSolDB_water | 715 | 714 | 244.27 | 532.88 | -2.18 | -7.60 | 1.61 |
| Biogen | 2173 | 2172 | 314.39 | 447.90 | -3.92 | -6.67 | -3.19 |
| CASR1 | 19619 | 19519 | 264.64 | 564.14 | -2.84 | -12.00 | 2.14 |

## Overlap with AqSolDB

| source | unique_inchikey | overlap_with_AqSolDB | new_vs_AqSolDB |
|---|---|---|---|
| ASAP_KSOL | 418 | 0 | 418 |
| AqSolDB | 9604 | 9604 | 0 |
| BigSolDB_water | 714 | 262 | 452 |
| Biogen | 2172 | 9 | 2163 |
| CASR1 | 19519 | 9128 | 10391 |

## Notes

- CASR-1 is the largest contributor (~19.9k). It overlaps heavily with AqSolDB; the union is ~23k unique compounds.
- Biogen is pH 6.8, log10(µg/mL), converted to logS(mol/L).
- ASAP KSOL is kinetic solubility in µM, converted to logS(mol/L).
- BigSolDB is filtered to water at 293-303 K; only ~716 unique aqueous solutes remain.
- Duplicate compounds are merged by InChIKey using the median logS; source provenance is retained in `sources`.
- Extremely low/high logS values outside [-12, 3] were removed.
- **These are still small molecules.** The pilot conjugates (MW 726-977) remain outside the training domain.

## Public datasets checked

| Dataset | Size | Access | Suitability |
|---|---|---|---|
| AqSolDB | 9,982 compounds | Harvard Dataverse / GitHub | standard benchmark; small molecules |
| CASR-1 | 19,942 compounds | GitHub `dataset.csv`; paper DOI 10.1002/advs.202511667 | best public expansion; drug-like; room temperature |
| Biogen ADME | 2,173 compounds | HuggingFace / Polaris | high-quality; pH 6.8 |
| ASAP/OpenADMET KSOL | 477 compounds | HuggingFace / Polaris | external test / small fine-tune |
| BigSolDB 2.1 | 112,465 values / 1,525 compounds | HuggingFace / Zenodo | mostly organic solvents; ~716 aqueous solutes at room temp |
| Wiki-pS0 | 3,667 molecules | public | intrinsic solubility; external validation |
| SolCbio3 | 2,740 molecules | Zenodo | intrinsic solubility; external validation |
| OCHEM | ~51k solubility entries | OCHEM | larger but heterogeneous; access/curation required |

## Conclusion

- Public data can expand the labeled set from ~10k to ~23k unique compounds, but not to 100k unique aqueous compounds.
- The main problem is not only volume: the conjugates are structurally far from all public small-molecule data.
- The highest-value next data is **conjugate-specific experimental solubility**, not more small molecules.

## Files

- `data/processed/merged_solubility.csv`
- `results/metrics/merged_source_summary.csv`
- `results/metrics/merged_overlap_with_aqsoldb.csv`