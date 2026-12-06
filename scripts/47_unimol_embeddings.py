#!/usr/bin/env python3
"""Extract Uni-Mol (v1 / v2) frozen embeddings for all datasets.

Uni-Mol is a 3D molecular foundation model. We use it as a frozen feature
extractor and train a lightweight probe; this avoids fine-tuning an 84M model
on 8k labels while still using the pretrained 3D representation.

Outputs
-------
data/processed/unimol/{model_name}/{split}.npz
  keys: smiles (object), emb (float32), logS (float32, may be NaN)

Run
---
python scripts/47_unimol_embeddings.py --models unimolv1 unimolv2
"""

from __future__ import annotations

import argparse
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/processed/unimol"
os.environ.setdefault("HF_ENDPOINT", "https://hf-mirror.com")


def load_smiles(path: str, col: str = "SMILES"):
    df = pd.read_csv(ROOT / path)
    if col not in df.columns:
        col = "smiles"
    df = df[df[col].notna()].copy()
    y = df["logS"].astype(float).values if "logS" in df.columns else np.full(len(df), np.nan)
    return df[col].astype(str).tolist(), y


def extract(model_name: str, model_size: str, smiles: list[str], batch_size: int = 64):
    from unimol_tools import UniMolRepr

    t = time.time()
    repr_obj = UniMolRepr(
        data_type="molecule",
        batch_size=batch_size,
        model_name=model_name,
        model_size=model_size,
        use_cuda=True,
        use_ddp=False,
        use_gpu="0",
        max_atoms=256,
    )
    out = repr_obj.get_repr(smiles, return_atomic_reprs=False)
    emb = np.asarray(out, dtype=np.float32)
    print(f"{model_name}/{model_size}: {emb.shape} in {time.time()-t:.1f}s", flush=True)
    return emb


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", nargs="+", default=["unimolv1", "unimolv2"])
    ap.add_argument("--model-size", default="84m")
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--splits", nargs="+", default=None,
                    help="subset of train/valid/test/benchmark/pilot/expanded/beam/mini")
    args = ap.parse_args()

    datasets = {
        "train": ("data/processed/train.csv", "SMILES"),
        "valid": ("data/processed/valid.csv", "SMILES"),
        "test": ("data/processed/test.csv", "SMILES"),
        "benchmark": ("data/processed/literature_linker_payload_benchmark_v2.csv", "smiles"),
        "pilot": ("data/processed/pilot_conjugates.csv", "SMILES"),
        "expanded": ("data/processed/expanded_conjugates.csv", "SMILES"),
        "beam": ("results/metrics/beam_search_top100_with_xgb_esol.csv", "SMILES"),
        "mini": ("data/processed/mini_beam_conjugates.csv", "SMILES"),
    }
    if args.splits:
        datasets = {k: v for k, v in datasets.items() if k in args.splits}

    for model_name in args.models:
        model_dir = OUT / model_name
        model_dir.mkdir(parents=True, exist_ok=True)
        for split, (path, col) in datasets.items():
            out_path = model_dir / f"{split}.npz"
            if out_path.exists():
                print(f"cached {out_path}", flush=True)
                continue
            if not (ROOT / path).exists():
                print(f"skip missing {path}", flush=True)
                continue
            smiles, y = load_smiles(path, col)
            print(f"{model_name} {split}: {len(smiles)} molecules", flush=True)
            emb = extract(model_name, args.model_size, smiles, args.batch_size)
            if emb.shape[0] != len(smiles):
                print(f"WARNING: {split} embedding rows {emb.shape[0]} != {len(smiles)}", flush=True)
                n = min(emb.shape[0], len(smiles))
                smiles, y, emb = smiles[:n], y[:n], emb[:n]
            np.savez_compressed(
                out_path,
                smiles=np.asarray(smiles, dtype=object),
                emb=emb,
                logS=y.astype(np.float32),
            )
            print(f"saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
