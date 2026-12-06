#!/usr/bin/env python3
"""Curate AqSolDB and produce a scaffold split (train/valid/test).

Input:
    data/raw/aqsoldb/data_curated.csv

Outputs:
    data/processed/aqsoldb_clean.csv
    data/processed/aqsoldb_invalid.csv
    data/processed/train.csv
    data/processed/valid.csv
    data/processed/test.csv
    data/processed/scaffold_split_summary.csv
    data/processed/scaffold_split_manifest.json
    data/processed/aqsoldb_data_card.md
    results/figures/aqsoldb_logS_by_split.png

Run:
    python scripts/01_curate_aqsoldb.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import GroupShuffleSplit

RDLogger.DisableLog("rdApp.*")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_mol(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "rdkit_parse_failed"
    return mol, ""


def choose_parent(mol: Chem.Mol):
    """Return (parent_mol, n_fragments).

    For salts/mixtures, use the largest fragment containing carbon.
    """
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    n_frags = len(frags)
    if n_frags == 1:
        return mol, 1

    valid = []
    for frag in frags:
        try:
            Chem.SanitizeMol(frag)
            valid.append(frag)
        except Exception:
            continue
    if not valid:
        return mol, n_frags

    organic = [f for f in valid if any(a.GetSymbol() == "C" for a in f.GetAtoms())]
    pool = organic if organic else valid
    parent = max(pool, key=lambda m: m.GetNumHeavyAtoms())
    return parent, n_frags


def parent_key(mol: Chem.Mol) -> str:
    try:
        return Chem.MolToInchiKey(mol)
    except Exception:
        return Chem.MolToSmiles(mol, isomericSmiles=True)


def scaffold_info(parent_mol: Chem.Mol, fallback_key: str) -> tuple[str, str]:
    """Return (scaffold_group, murcko_scaffold).

    Acyclic molecules are grouped by parent InChIKey so different salt forms
    of the same parent stay together and do not leak across splits.
    """
    try:
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=parent_mol, includeChirality=False)
    except Exception:
        scaf = ""
    if not scaf:
        return f"ACYCLIC::{fallback_key}", ""
    return f"SCAFFOLD::{scaf}", scaf


def parent_descriptors(mol: Chem.Mol) -> dict:
    return {
        "parent_mw": Descriptors.MolWt(mol),
        "parent_logp": Crippen.MolLogP(mol),
        "parent_tpsa": rdMolDescriptors.CalcTPSA(mol),
        "parent_hbd": rdMolDescriptors.CalcNumHBD(mol),
        "parent_hba": rdMolDescriptors.CalcNumHBA(mol),
        "parent_rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "parent_heavy_atoms": mol.GetNumHeavyAtoms(),
        "parent_rings": rdMolDescriptors.CalcNumRings(mol),
        "parent_aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
    }


def markdown_table(df: pd.DataFrame, index: bool = True) -> str:
    """Small Markdown table writer (avoids the optional tabulate dependency)."""
    cols = list(df.columns)
    header = ([""] if index else []) + cols
    lines = ["| " + " | ".join(str(c) for c in header) + " |"]
    lines.append("|" + "|".join(["---"] * len(header)) + "|")
    for idx, row in df.iterrows():
        vals = ([str(idx)] if index else []) + [str(row[c]) for c in cols]
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def balanced_group_split(clean: pd.DataFrame, base_seed: int, n_seeds: int = 1000) -> dict:
    """Scaffold-disjoint split with a seed search.

    GroupShuffleSplit keeps scaffolds disjoint. We search seeds and choose the
    split minimizing a weighted deviation from target row proportions, logS
    distribution, acyclic fraction, and multi-fragment fraction.
    """
    groups = clean["scaffold_group"].astype(str).values
    n_total = len(clean)
    splits = ["train", "valid", "test"]
    target_ratio = {"train": 0.8, "valid": 0.1, "test": 0.1}
    overall_logS = float(clean["logS"].mean())
    overall_acyclic = float(clean["scaffold_group"].str.startswith("ACYCLIC::").mean())
    overall_multi = float((clean["n_fragments"] > 1).mean())

    best = None
    for seed in range(base_seed, base_seed + n_seeds):
        gss_test = GroupShuffleSplit(n_splits=1, test_size=0.10, random_state=seed)
        train_val_idx, test_idx = next(gss_test.split(clean, groups=groups))

        gss_valid = GroupShuffleSplit(
            n_splits=1, test_size=1 / 9, random_state=seed + 1
        )
        train_idx_local, valid_idx_local = next(
            gss_valid.split(clean.iloc[train_val_idx], groups=groups[train_val_idx])
        )
        train_idx = train_val_idx[train_idx_local]
        valid_idx = train_val_idx[valid_idx_local]

        split_arr = np.array(["train"] * n_total, dtype=object)
        split_arr[valid_idx] = "valid"
        split_arr[test_idx] = "test"

        counts = {k: int((split_arr == k).sum()) for k in splits}
        row_dev = max(abs(counts[k] / n_total - target_ratio[k]) for k in splits)
        logS_means = {
            k: float(clean.loc[split_arr == k, "logS"].mean()) for k in splits
        }
        logS_dev = max(abs(logS_means[k] - overall_logS) for k in splits)
        acyclic = {
            k: float(
                clean.loc[split_arr == k, "scaffold_group"]
                .str.startswith("ACYCLIC::")
                .mean()
            )
            for k in splits
        }
        acyclic_dev = max(abs(acyclic[k] - overall_acyclic) for k in splits)
        multi = {
            k: float((clean.loc[split_arr == k, "n_fragments"] > 1).mean())
            for k in splits
        }
        multi_dev = max(abs(multi[k] - overall_multi) for k in splits)

        score = row_dev * 20 + logS_dev + 2 * acyclic_dev + 2 * multi_dev
        if best is None or score < best["score"]:
            best = {
                "score": score,
                "split": split_arr,
                "counts": counts,
                "seed": seed,
                "row_dev": row_dev,
                "logS_dev": logS_dev,
                "acyclic_dev": acyclic_dev,
                "multi_dev": multi_dev,
                "logS_means": logS_means,
                "acyclic_fractions": acyclic,
                "multi_fractions": multi,
            }
    if best is None:
        raise RuntimeError("Could not find a valid scaffold split")
    return best


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="data/raw/aqsoldb/data_curated.csv")
    ap.add_argument("--outdir", default="data/processed")
    ap.add_argument("--figdir", default="results/figures")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    input_path = Path(args.input)
    outdir = Path(args.outdir)
    figdir = Path(args.figdir)
    outdir.mkdir(parents=True, exist_ok=True)
    figdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    required = ["SMILES", "Solubility", "InChIKey", "Group"]
    missing_cols = [c for c in required if c not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    df = df.copy()
    df["logS"] = pd.to_numeric(df["Solubility"], errors="coerce")
    df["SD"] = pd.to_numeric(df["SD"], errors="coerce") if "SD" in df else np.nan
    df["Occurrences"] = (
        pd.to_numeric(df["Occurrences"], errors="coerce") if "Occurrences" in df else np.nan
    )

    rows: list[dict] = []
    invalid: list[dict] = []
    for i, row in df.iterrows():
        mol, reason = parse_mol(str(row["SMILES"]))
        if mol is None:
            invalid.append({**row.to_dict(), "reason": reason})
            continue

        parent, n_frags = choose_parent(mol)
        parent_smiles = Chem.MolToSmiles(parent, isomericSmiles=True)
        pkey = parent_key(parent)
        scaf_group, murcko_scaf = scaffold_info(parent, pkey)

        rec = {
            "ID": row.get("ID"),
            "Name": row.get("Name"),
            "InChIKey": row.get("InChIKey"),
            "SMILES_raw": row.get("SMILES"),
            "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
            "parent_smiles": parent_smiles,
            "parent_inchikey": pkey,
            "n_fragments": n_frags,
            "scaffold_group": scaf_group,
            "murcko_scaffold": murcko_scaf,
            "logS": row["logS"],
            "SD": row.get("SD"),
            "Occurrences": row.get("Occurrences"),
            "Group": row.get("Group"),
            "source_row": int(i),
        }
        rec.update(parent_descriptors(parent))
        rows.append(rec)

    clean = pd.DataFrame(rows)
    invalid_df = pd.DataFrame(invalid)
    clean = clean.dropna(subset=["logS"]).reset_index(drop=True)

    clean.to_csv(outdir / "aqsoldb_clean.csv", index=False)
    if len(invalid_df):
        invalid_df.to_csv(outdir / "aqsoldb_invalid.csv", index=False)
    else:
        invalid_df.to_csv(outdir / "aqsoldb_invalid.csv", index=False)

    # ---- Scaffold split -------------------------------------------------
    split_result = balanced_group_split(clean, base_seed=args.seed, n_seeds=1000)
    split = split_result["split"]
    clean["split"] = split
    # Re-save the clean table with the split column included.
    clean.to_csv(outdir / "aqsoldb_clean.csv", index=False)

    for name in ["train", "valid", "test"]:
        clean[clean["split"] == name].to_csv(outdir / f"{name}.csv", index=False)

    summary = (
        clean.groupby("split")
        .agg(
            n=("logS", "size"),
            pct=("logS", lambda s: 100 * len(s) / len(clean)),
            logS_mean=("logS", "mean"),
            logS_median=("logS", "median"),
            logS_sd=("logS", "std"),
            logS_min=("logS", "min"),
            logS_max=("logS", "max"),
            mw_mean=("parent_mw", "mean"),
            n_scaffolds=("scaffold_group", "nunique"),
        )
        .reindex(["train", "valid", "test"])
    )
    summary.to_csv(outdir / "scaffold_split_summary.csv")

    scaf_sets = {
        s: set(clean.loc[clean["split"] == s, "scaffold_group"])
        for s in ["train", "valid", "test"]
    }
    overlaps = {
        "train_valid": len(scaf_sets["train"] & scaf_sets["valid"]),
        "train_test": len(scaf_sets["train"] & scaf_sets["test"]),
        "valid_test": len(scaf_sets["valid"] & scaf_sets["test"]),
    }

    largest_scaffolds = (
        clean.groupby("scaffold_group").size().sort_values(ascending=False).head(10)
    )
    n_acyclic = int(clean["scaffold_group"].str.startswith("ACYCLIC::").sum())
    n_multi_frag = int((clean["n_fragments"] > 1).sum())
    n_parent_dupes = int(clean["parent_inchikey"].duplicated().sum())

    manifest = {
        "source": str(input_path),
        "source_sha256": sha256(input_path),
        "clean_sha256": sha256(outdir / "aqsoldb_clean.csv"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "seed": args.seed,
        "seed_selected": split_result["seed"],
        "seed_search": [args.seed, args.seed + 999],
        "target_ratios": {"train": 0.8, "valid": 0.1, "test": 0.1},
        "actual_ratios": {k: round(float(v), 4) for k, v in summary["pct"].items()},
        "row_deviation_max": split_result["row_dev"],
        "logS_deviation_max": split_result["logS_dev"],
        "acyclic_fraction_overall": float(
            clean["scaffold_group"].str.startswith("ACYCLIC::").mean()
        ),
        "acyclic_fraction_split": split_result["acyclic_fractions"],
        "acyclic_deviation_max": split_result["acyclic_dev"],
        "multifrag_fraction_overall": float((clean["n_fragments"] > 1).mean()),
        "multifrag_fraction_split": split_result["multi_fractions"],
        "multifrag_deviation_max": split_result["multi_dev"],
        "split_logS_mean": split_result["logS_means"],
        "n_input_rows": int(len(df)),
        "n_valid_rows": int(len(clean)),
        "n_invalid_rows": int(len(invalid_df)),
        "n_missing_logS": int(df["logS"].isna().sum()),
        "n_multi_fragment": n_multi_frag,
        "n_acyclic": n_acyclic,
        "n_parent_inchikey_duplicates": n_parent_dupes,
        "scaffold_overlap": overlaps,
        "split_counts": {k: int(v) for k, v in summary["n"].items()},
        "split_pct": {k: round(float(v), 2) for k, v in summary["pct"].items()},
        "largest_scaffold_groups": {k: int(v) for k, v in largest_scaffolds.items()},
    }
    (outdir / "scaffold_split_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # ---- Figure ---------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 4.5))
    bins = np.linspace(clean["logS"].min(), clean["logS"].max(), 50)
    for name, color in [("train", "#4C78A8"), ("valid", "#F58518"), ("test", "#54A24B")]:
        vals = clean.loc[clean["split"] == name, "logS"]
        ax.hist(vals, bins=bins, alpha=0.45, label=f"{name} (n={len(vals)})", color=color)
    ax.set_xlabel("AqSolDB logS (mol/L)")
    ax.set_ylabel("Count")
    ax.set_title("AqSolDB scaffold split: logS distribution")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(figdir / "aqsoldb_logS_by_split.png", dpi=180)
    plt.close(fig)

    # ---- Data card ------------------------------------------------------
    group_counts = clean["Group"].value_counts().reindex(["G1", "G2", "G3", "G4", "G5"])
    group_counts = group_counts.fillna(0).astype(int)
    group_table = pd.DataFrame({"n": group_counts})
    split_table = summary.copy()
    for col in [
        "pct",
        "logS_mean",
        "logS_median",
        "logS_sd",
        "logS_min",
        "logS_max",
        "mw_mean",
    ]:
        split_table[col] = split_table[col].map(lambda x: f"{x:.2f}")

    invalid_lines = "None"
    if len(invalid_df):
        invalid_lines = "\n".join(
            f"- `{row.get('ID')}` / {row.get('Name')} / `{row.get('SMILES')}` / {row.get('reason')}"
            for _, row in invalid_df.iterrows()
        )

    largest_lines = "\n".join(
        f"- `{k}`: {v} rows" for k, v in largest_scaffolds.items()
    )

    card = f"""# AqSolDB data card

**Created (UTC):** {manifest['created_utc']}
**Source file:** `{input_path}`
**Source SHA256:** `{manifest['source_sha256']}`
**Clean file:** `data/processed/aqsoldb_clean.csv`
**Clean SHA256:** `{manifest['clean_sha256']}`

## Provenance

- Official dataset DOI: [10.7910/DVN/OVHAW8](https://doi.org/10.7910/DVN/OVHAW8)
- Official landing page: <https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/OVHAW8>
- The CSV used here was downloaded from the official code repository's results folder:
  <https://github.com/mcsorkun/AqSolDB/blob/master/results/data_curated.csv>
- Paper: Sorkun, Khetan & Er, *Scientific Data* 6, 143 (2019), <https://doi.org/10.1038/s41597-019-0151-1>
- License: CC0 1.0

> The Harvard Dataverse endpoint was not directly reachable from the sandbox used for this run; the official GitHub `results/data_curated.csv` was used. The SHA256 above pins the exact file.

## Counts

| Item | Value |
|---|---|
| Input rows | {len(df)} |
| Valid rows (parsed, non-missing logS) | {len(clean)} |
| Invalid SMILES rows | {len(invalid_df)} |
| Missing logS | {manifest['n_missing_logS']} |
| Unique InChIKey (input) | {df['InChIKey'].nunique()} |
| Multi-fragment rows (salts/mixtures) | {n_multi_frag} |
| Acyclic molecules | {n_acyclic} |
| Duplicate parent InChIKey rows | {n_parent_dupes} |

## Solubility label (logS, mol/L)

| Statistic | Value |
|---|---|
| Mean | {clean['logS'].mean():.2f} |
| Median | {clean['logS'].median():.2f} |
| SD | {clean['logS'].std():.2f} |
| Min | {clean['logS'].min():.2f} |
| Max | {clean['logS'].max():.2f} |
| Q1 | {clean['logS'].quantile(0.25):.2f} |
| Q3 | {clean['logS'].quantile(0.75):.2f} |

## Reliability groups

{markdown_table(group_table)}

## Scaffold split

Method: GroupShuffleSplit on Murcko scaffolds (parent molecule; largest carbon-containing fragment).
Acyclic molecules are grouped by parent InChIKey (salt forms of the same parent stay together).
Seed search over `{args.seed}`–`{args.seed + 999}`; selected seed `{split_result['seed']}`.
Exact 80/10/10 is not enforced because the largest scaffold group is large; forcing exact ratios distorts composition.
Max deviations: row {split_result['row_dev']:.3f}, logS {split_result['logS_dev']:.3f}, acyclic {split_result['acyclic_dev']:.3f}, multi-fragment {split_result['multi_dev']:.3f}.

{markdown_table(split_table)}

**Scaffold overlap:** train/valid = {overlaps['train_valid']}, train/test = {overlaps['train_test']}, valid/test = {overlaps['valid_test']} (all should be 0).

### Largest scaffold groups

{largest_lines}

## Invalid rows

{invalid_lines}

## Notes and caveats

- **Two N-oxide SMILES** in the source file are invalid under RDKit's valence model and were dropped; they are saved in `aqsoldb_invalid.csv` for manual curation.
- **Salts/mixtures:** {n_multi_frag} rows contain more than one fragment. The parent (largest carbon-containing fragment) is used for scaffolds and parent descriptors; the full SMILES and original row are retained.
- **Parent duplicates:** {n_parent_dupes} rows share a parent InChIKey after salt/mixture stripping. They are kept because the measured solubility may refer to different salt forms; deduplicate later if training on parents only.
- **Split is scaffold-disjoint; seed search balances row proportions, logS, acyclic fraction, and multi-fragment fraction.** Actual ratios are reported; exact 80/10/10 was not enforced because it would distort composition.
- **Applicability domain:** AqSolDB is small-molecule data; the MSA-2–SN38 conjugates will be out-of-domain. Use predictions for ranking and attach uncertainty; calibrate experimentally.

## Files

- `data/processed/aqsoldb_clean.csv` — curated rows with `split`
- `data/processed/train.csv`, `valid.csv`, `test.csv`
- `data/processed/scaffold_split_summary.csv`
- `data/processed/scaffold_split_manifest.json`
- `data/processed/aqsoldb_invalid.csv`
- `results/figures/aqsoldb_logS_by_split.png`
"""
    (outdir / "aqsoldb_data_card.md").write_text(card, encoding="utf-8")

    print(f"Input rows: {len(df)}")
    print(f"Valid rows: {len(clean)}; invalid: {len(invalid_df)}")
    print("\nSplit summary:")
    print(summary.to_string())
    print("\nScaffold overlap:", overlaps)
    print(
        f"Selected split seed: {split_result['seed']} "
        f"(row dev {split_result['row_dev']:.4f}, logS dev {split_result['logS_dev']:.3f}, "
        f"acyclic dev {split_result['acyclic_dev']:.3f}, multi-frag dev {split_result['multi_dev']:.3f})"
    )
    print(f"\nOutputs written to {outdir}/")


if __name__ == "__main__":
    main()
