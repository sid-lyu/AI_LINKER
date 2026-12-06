#!/usr/bin/env python3
"""Design a 10^9-scale conjugate space without materializing it.

The current materialized library has 882,073 conjugates.  A 10^9 library
cannot be stored as a CSV on this machine (SMILES alone ~200 GB; descriptors
~1 TB; disk 242 GB).  This script:

    1. computes the combinatorial space size for several fragment/position designs
    2. estimates the valid/unique yield from the 3-fragment run
    3. estimates storage and compute costs
    4. recommends a non-enumerated search design

Outputs:
    results/metrics/billion_space_design.csv
    reports/billion_space_design.md

Run:
    python scripts/21_billion_space_design.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

# From the 3-fragment run: 45^3 combinations per class x 5 classes x 6 architectures
# = 2,733,750 theoretical; 808,720 materialized -> ~0.296 yield.
YIELD_ESTIMATE = 808_720 / (45**3 * 5 * 6)
BYTES_PER_SMILES = 200  # rough CSV footprint per row, including metadata
DESCRIPTOR_BYTES = 500  # rough per-row descriptor footprint

# Measured Chemprop ensemble throughput on the RTX 3080 Ti
CHEMPROP_RATE = 8214 / 49.7  # molecules / second
# Measured 3-fragment enumeration time
ENUM_SECONDS_808K = 304.8


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    rows = []
    for n_frag in [45, 80, 104]:
        for n_pos in [2, 3, 4, 5]:
            theoretical = (n_frag**n_pos) * 5 * 6
            estimated = theoretical * YIELD_ESTIMATE
            storage_gb = estimated * (BYTES_PER_SMILES + DESCRIPTOR_BYTES) / 1e9
            enum_hours = ENUM_SECONDS_808K * (estimated / 808_720) / 3600
            chemprop_days = estimated / CHEMPROP_RATE / 86400
            rows.append(
                {
                    "n_fragments": n_frag,
                    "n_positions": n_pos,
                    "theoretical_space": theoretical,
                    "estimated_valid_unique": estimated,
                    "storage_gb": storage_gb,
                    "enumeration_hours_8workers": enum_hours,
                    "chemprop_days": chemprop_days,
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(root / "results/metrics/billion_space_design.csv", index=False)

    # Highlight the 4-position / 104-fragment design
    target = df[(df.n_fragments == 104) & (df.n_positions == 4)].iloc[0]

    def sci(x: float) -> str:
        return f"{x:.2e}"

    lines = [
        "# 10^9-scale conjugate space: design and limits",
        "",
        "## Current state",
        "",
        "- Materialized library: **882,073** unique conjugates.",
        "- 2-fragment: 94,783; 3-fragment: 808,720; merged/deduplicated.",
        "",
        "## Can we materialize 10^9?",
        "",
        "No, not on this machine:",
        "",
        "- SMILES CSV alone: ~200 GB; with descriptors ~1 TB; available disk ~242 GB.",
        "- Enumeration at the measured 3-fragment rate: ~4 days (8 workers).",
        "- Chemprop scoring at 165 molecules/s: ~70 days.",
        "",
        "This is exactly why Enamine REAL, V-SYNTHES2, and SpaceHASTEN use",
        "**non-enumerated / synthon-based search** instead of materializing the space.",
        "",
        "## Space-size options",
        "",
        "Yield estimate from the 3-fragment run: **{:.1f}%** of theoretical combinations survive validity/dedup filters.".format(YIELD_ESTIMATE * 100),
        "",
        "| fragments | positions | theoretical space | estimated valid/unique | storage (GB) | enum (h, 8 workers) | Chemprop (days) |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df.iterrows():
        lines.append(
            f"| {int(r['n_fragments'])} | {int(r['n_positions'])} | {sci(r['theoretical_space'])} | "
            f"{sci(r['estimated_valid_unique'])} | {r['storage_gb']:.0f} | {r['enumeration_hours_8workers']:.1f} | "
            f"{r['chemprop_days']:.1f} |"
        )

    lines += [
        "",
        "## Recommended design",
        "",
        f"- **104 fragments x 4 linker positions x 5 linker classes x 6 architectures**",
        f"- Theoretical space: **{sci(target['theoretical_space'])}**; estimated valid/unique: **{sci(target['estimated_valid_unique'])}** — i.e. ~10^9.",
        "- Do **not** materialize it. Use a non-enumerated search:",
        "  1. sample 10^6 random 4-fragment combinations as a training/validation set;",
        "  2. train a cheap surrogate (fragment-level rules + XGBoost) on a small Chemprop seed;",
        "  3. search the space with beam search / genetic algorithm / synthon replacement;",
        "  4. assemble and score only the top 10^4–10^5 candidates;",
        "  5. run Chemprop on the top 10^3 and rank.",
        "",
        "This is the same logic as V-SYNTHES2 (173B synthon space) and SpaceHASTEN (48B non-enumerated space).",
        "",
        "## What the paper can claim",
        "",
        "- **\"We searched a virtual combinatorial space of ~10^9 conjugates\"** — true if the search samples the space.",
        "- **\"We enumerated 10^9 molecules\"** — false; do not claim it.",
        "- Report the sampling/search coverage, the surrogate recall, and the experimental validation.",
        "",
        "## Files",
        "",
        "- `results/metrics/billion_space_design.csv`",
        "- `reports/billion_space_design.md`",
    ]
    (root / "reports/billion_space_design.md").write_text("\n".join(lines), encoding="utf-8")

    print(df.to_string(index=False))
    print(f"\nRecommended 104x4 design: {target['theoretical_space']:.2e} theoretical, {target['estimated_valid_unique']:.2e} estimated valid/unique")
    print("Wrote reports/billion_space_design.md")


if __name__ == "__main__":
    main()
