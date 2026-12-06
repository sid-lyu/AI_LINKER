# PIR prototype v2: valid splits

Release classes from architecture rules: 0 slow, 1 medium, 2 fast.

| split | n | Morgan acc | Mechanistic acc | Hybrid acc | Morgan F1 | Mechanistic F1 | Hybrid F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| random | 6000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| scaffold | 5585 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| holdout_B | 5926 | 1.000 | 0.983 | 1.000 | 0.500 | 0.496 | 1.000 |
| holdout_C | 3177 | 0.850 | 0.001 | 0.850 | 0.306 | 0.001 | 0.460 |
| holdout_D | 3111 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| holdout_F | 3055 | 1.000 | 0.000 | 0.077 | 1.000 | 0.000 | 0.072 |

## Notes

- `random`: stratified 80/20; all classes present.
- `scaffold`: Murcko scaffold GroupShuffleSplit 80/20; tries seeds until all classes in train.
- `holdout_B/C/D/F`: leave-one-fast-architecture-out; A (medium) and E (slow) remain in train.
- A and E cannot be held out completely: their release class exists only in that architecture.
- Labels are rule-based; high accuracy is rule reproduction, not experimental kinetics.

## Honest interpretation

1. **Random and scaffold splits are saturated at 1.0** for all feature sets: the release
   label is a deterministic function of architecture/linkage, and both Morgan fingerprints
   and mechanistic features can recover it.
2. **Architecture-held-out is not consistently improved by mechanistic features.**
   - Holdout B: hybrid 1.000, Morgan 1.000;
   - Holdout C: Morgan 0.850, mechanistic 0.001, hybrid 0.850 — mechanistic features hurt;
   - Holdout D: all 1.000;
   - Holdout F: Morgan 1.000, mechanistic 0.000, hybrid 0.077 — mechanistic features fail.
3. The mechanistic vector is mostly **linkage one-hot + counts**, not real physical
   chemistry (pKa, steric, solvation, DFT barrier). When the held-out architecture
   combines linkages in an unseen way, the one-hot representation misleads the model.
4. **PIR as implemented is a negative result.** It does not demonstrate that physics
   features improve OOD release prediction. Real hydrolysis half-life data and genuinely
   physical descriptors are required.


