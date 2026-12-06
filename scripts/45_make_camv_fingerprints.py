#!/usr/bin/env python3
"""Extract Chemprop ensemble fingerprints (300-d, averaged over 5 models).

These fingerprints are used as an OPTIONAL fourth view in CAMV-Net. They are a
learned representation, not a label; no Chemprop prediction is used here.

Outputs
-------
data/processed/camv_fp/{train,valid,test,benchmark,pilot,expanded,beam,mini,virtual}.csv
Each file has the original key columns + fp_0 ... fp_299.

Run
---
python scripts/45_make_camv_fingerprints.py
"""

from __future__ import annotations

import argparse
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/processed/camv_fp"


def run_fp(smiles: pd.Series, name: str, models: list[str], n_models: int) -> pd.DataFrame:
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        inp = td / "input.csv"
        pd.DataFrame({"SMILES": smiles.astype(str).values}).to_csv(inp, index=False)
        out = td / "fp.csv"
        cmd = [
            "chemprop", "fingerprint",
            "-i", str(inp),
            "-o", str(out),
            "-s", "SMILES",
            "--model-paths", *models,
            "--ffn-block-index", "0",
            "--accelerator", "gpu",
            "--devices", "1",
        ]
        subprocess.run(cmd, check=True, cwd=ROOT)
        files = sorted(td.glob("fp_*.csv"))
        if len(files) != n_models:
            raise RuntimeError(f"{name}: expected {n_models} fingerprint files, got {len(files)}")
        mats = [pd.read_csv(f).values for f in files]
        fp = np.mean(mats, axis=0)
        cols = [f"fp_{i}" for i in range(fp.shape[1])]
        df = pd.DataFrame(fp, columns=cols)
        df.insert(0, "SMILES", smiles.astype(str).values)
        OUT.mkdir(parents=True, exist_ok=True)
        df.to_csv(OUT / f"{name}.csv", index=False)
        print(f"{name}: {df.shape} -> {OUT / f'{name}.csv'}", flush=True)
        return df


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-models", type=int, default=5)
    args = ap.parse_args()
    models = [
        str(ROOT / f"models/chemprop_solubility_ensemble/model_{i}/best.pt")
        for i in range(args.n_models)
    ]

    for split in ["train", "valid", "test"]:
        df = pd.read_csv(ROOT / f"data/processed/{split}.csv")
        df = df[df["SMILES"].notna()]
        run_fp(df["SMILES"], split, models, args.n_models)

    bench = pd.read_csv(ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv")
    bench = bench[bench["smiles"].notna() & (bench["smiles"].astype(str).str.len() > 0)]
    run_fp(bench["smiles"], "benchmark", models, args.n_models)

    for name, path, col in [
        ("pilot", "data/processed/pilot_conjugates.csv", "SMILES"),
        ("expanded", "data/processed/expanded_conjugates.csv", "SMILES"),
        ("beam", "results/metrics/beam_search_top100_with_xgb_esol.csv", "SMILES"),
        ("mini", "data/processed/mini_beam_conjugates.csv", "SMILES"),
    ]:
        p = ROOT / path
        if not p.exists():
            continue
        df = pd.read_csv(p)
        if col not in df.columns:
            continue
        run_fp(df[col], name, models, args.n_models)

    virt = pd.read_csv(ROOT / "data/processed/camv_virtual_distill.csv")
    run_fp(virt["SMILES"], "virtual", models, args.n_models)


if __name__ == "__main__":
    main()
