# Literature/patent evidence v2 (200 rows)

## Composition

| tier | rows | meaning |
|---|---:|---|
| A | 35 | manually curated v1 (high confidence) |
| B | 100 | auto-extracted, numeric value + known molecule |
| C | 40 | auto-extracted qualitative / negative findings |
| P | 25 | patent abstracts (qualitative / context) |

- Unique sources: **61**
- Patents: **27**
- Rows with a numeric value: **143**
- Rows with a known molecule: **177**
- Polarity: positive 123, negative 58, mixed 0, neutral 19
- `use_for`: rule 35, numeric_candidate 7, negative_context 53, context 105

## How to use

- **Tier A** is the curated evidence for rules and candidate selection.
- **Tier B** is for hypothesis generation and retrospective checks; audit the quote before citing.
- **Tier C** is mainly negative/qualitative evidence; use it to avoid over-optimistic rules.
- **Tier P** is patent abstract context; patent full text is not available.
- Only `use_for=numeric_candidate` (7 rows) is a candidate for numbers; audit the quote first.
- No row is a substitute for a conjugate-specific experiment.

## Important caveat

Auto-extracted values are sentence-level. A number may refer to a different compound, a different assay, or a formulation rather than the free conjugate. Always check `evidence_quote` and the source before using a row quantitatively.

## Files

- `data/processed/literature_evidence_table_v2.csv`
- `data/processed/literature_numeric_candidates.csv`
- `data/processed/literature_negative_samples.csv`