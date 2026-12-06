#!/usr/bin/env python3
"""Merge the 2-fragment and 3-fragment large libraries, deduplicate by SMILES.

Outputs:
    data/processed/merged_large_conjugates.csv
    data/processed/merged_large_library_summary.json

Run:
    python scripts/19_merge_libraries.py
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    paths = [
        root / "data/processed/large_conjugates.csv",
        root / "data/processed/ultralarge_conjugates.csv",
    ]
    frames = []
    for path in paths:
        if path.exists():
            df = pd.read_csv(path)
            df["library"] = path.stem
            frames.append(df)
            print(f"{path.name}: {len(df):,}")
        else:
            print(f"{path.name}: missing, skipped")

    if not frames:
        raise FileNotFoundError("No large-library files found")

    combined = pd.concat(frames, ignore_index=True, sort=False)
    before = len(combined)
    combined = combined.drop_duplicates(subset=["SMILES"], keep="first").reset_index(drop=True)
    combined = combined.drop(columns=["ID"], errors="ignore")
    combined.insert(0, "ID", [f"MERGED-{i:07d}" for i in range(1, len(combined) + 1)])
    out = root / "data/processed/merged_large_conjugates.csv"
    combined.to_csv(out, index=False)

    summary = {
        "n_before_dedup": int(before),
        "n_after_dedup": int(len(combined)),
        "duplicates_removed": int(before - len(combined)),
        "architecture_counts": {k: int(v) for k, v in combined["architecture"].value_counts().items()},
        "library_counts": {k: int(v) for k, v in combined["library"].value_counts().items()},
        "mw_range": [float(combined["MW"].min()), float(combined["MW"].max())],
    }
    (root / "data/processed/merged_large_library_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
