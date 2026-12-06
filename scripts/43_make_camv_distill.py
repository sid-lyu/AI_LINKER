#!/usr/bin/env python3
"""Generate Chemprop teacher labels for virtual-library distillation.

The virtual conjugates have no experimental labels. This script uses the
existing Chemprop ensemble to produce SOFT labels for a training ablation.
These are not ground truth; models trained on them are evaluated only on real
AqSolDB and the external benchmark.

Run
---
python scripts/43_make_camv_distill.py --n 30000 --seed 42
"""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="data/processed/camv_virtual_distill.csv")
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data/processed/merged_large_conjugates.csv", usecols=["SMILES"])
    if args.n and args.n < len(df):
        df = df.sample(n=args.n, random_state=args.seed)
    inp = ROOT / "data/processed/_camv_distill_input.csv"
    raw = ROOT / "data/processed/_camv_distill_raw.csv"
    df[["SMILES"]].to_csv(inp, index=False)
    print(f"Wrote {len(df)} virtual SMILES to {inp}", flush=True)

    model_paths = [
        str(ROOT / f"models/chemprop_solubility_ensemble/model_{i}/best.pt")
        for i in range(5)
    ]
    cmd = [
        "chemprop", "predict",
        "-i", str(inp),
        "-o", str(raw),
        "-s", "SMILES",
        "--model-paths", *model_paths,
        "--uncertainty-method", "ensemble",
        "--accelerator", "gpu",
        "--devices", "1",
    ]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)

    pred = pd.read_csv(raw)
    out = pd.DataFrame(
        {
            "SMILES": pred["SMILES"],
            "teacher_logS": pred["logS"],
            "teacher_sd": pred.get("logS_unc", pd.Series([float("nan")] * len(pred))),
        }
    )
    out.to_csv(ROOT / args.out, index=False)
    print(out.describe().to_string())
    print(f"Wrote {len(out)} rows to {ROOT / args.out}")


if __name__ == "__main__":
    main()
