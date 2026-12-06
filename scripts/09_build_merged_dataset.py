#!/usr/bin/env python3
"""Build a merged aqueous-solubility dataset from public sources.

Sources:
    - AqSolDB (9,980 curated small molecules)
    - CASR-1 (19,942 drug/drug-like molecules; GitHub dataset.csv)
    - Biogen ADME solubility (2,173; pH 6.8, log10 ug/mL -> logS mol/L)
    - ASAP/OpenADMET KSOL (477; uM -> logS mol/L)
    - BigSolDB 2.1 water subset at 293-303 K

All values are converted to logS (log10 mol/L). Duplicate structures are
merged by InChIKey using the median logS; source provenance is retained.

Outputs:
    data/processed/merged_solubility.csv
    reports/merged_dataset_report.md

Run:
    python -I scripts/09_build_merged_dataset.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")


def enrich(df: pd.DataFrame, smiles_col: str, log_col: str, source: str) -> pd.DataFrame:
    rows = []
    for smiles, log_s in zip(df[smiles_col].astype(str), df[log_col]):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        if not any(atom.GetSymbol() == "C" for atom in mol.GetAtoms()):
            continue
        mw = Descriptors.MolWt(mol)
        if not (50 <= mw <= 1500):
            continue
        if not np.isfinite(float(log_s)):
            continue
        try:
            ik = Chem.MolToInchiKey(mol)
        except Exception:
            ik = ""
        if not ik:
            continue
        rows.append(
            {
                "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
                "InChIKey": ik,
                "logS": float(log_s),
                "source": source,
                "MW": mw,
                "cLogP": float(Crippen.MolLogP(mol)),
                "TPSA": float(rdMolDescriptors.CalcTPSA(mol)),
                "HBD": int(rdMolDescriptors.CalcNumHBD(mol)),
                "HBA": int(rdMolDescriptors.CalcNumHBA(mol)),
                "RotBonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
                "n_fragments": len(Chem.GetMolFrags(mol)),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    root = Path(".")
    sources = []

    # AqSolDB
    aq = pd.read_csv(root / "data/processed/aqsoldb_clean.csv")
    aq = aq[["SMILES", "logS"]].copy()
    sources.append(enrich(aq, "SMILES", "logS", "AqSolDB"))

    # CASR-1 (GitHub dataset.csv with SMILES + LogS(mol/L))
    casr = pd.read_csv(root / "data/external/casr1/dataset.csv")
    casr = casr[["smiles", "LogS(mol/L)"]].rename(columns={"smiles": "SMILES", "LogS(mol/L)": "logS"})
    sources.append(enrich(casr, "SMILES", "logS", "CASR1"))

    # Biogen: log10(ug/mL) at pH 6.8 -> logS(mol/L)
    bio = pd.read_csv(root / "data/external/biogen/solubility.csv").rename(
        columns={"SMILES": "SMILES", "log Solubility": "log_ug_ml"}
    )
    bio["MW_tmp"] = [Descriptors.MolWt(Chem.MolFromSmiles(s)) if Chem.MolFromSmiles(s) else np.nan for s in bio["SMILES"]]
    bio["logS"] = bio["log_ug_ml"] - 3.0 - np.log10(bio["MW_tmp"])
    sources.append(enrich(bio, "SMILES", "logS", "Biogen"))

    # ASAP KSOL: uM -> logS(mol/L)
    asap = pd.read_csv(root / "data/external/asap_ksol/ksol.csv")
    asap["logS"] = np.log10(asap["KSOL"].astype(float) * 1e-6)
    sources.append(enrich(asap, "SMILES", "logS", "ASAP_KSOL"))

    # BigSolDB water at 293-303 K
    big = pd.read_csv(root / "data/external/bigsoldb/BigSolDBv2.1.csv")
    water = big[big["Solvent"].astype(str).str.lower().str.strip().isin(["water", "h2o"])].copy()
    water = water[(water["Temperature_K"] >= 293) & (water["Temperature_K"] <= 303)]
    water = water.groupby("SMILES_Solute", as_index=False)["LogS(mol/L)"].median()
    water = water.rename(columns={"SMILES_Solute": "SMILES", "LogS(mol/L)": "logS"})
    sources.append(enrich(water, "SMILES", "logS", "BigSolDB_water"))

    raw = pd.concat(sources, ignore_index=True)
    raw = raw[(raw["logS"] >= -12.0) & (raw["logS"] <= 3.0)].copy()

    # Deduplicate by InChIKey: median logS; retain provenance.
    merged = (
        raw.groupby("InChIKey")
        .agg(
            SMILES=("SMILES", "first"),
            logS=("logS", "median"),
            logS_sd=("logS", "std"),
            n_measurements=("logS", "size"),
            sources=("source", lambda s: ";".join(sorted(set(s)))),
            MW=("MW", "first"),
            cLogP=("cLogP", "first"),
            TPSA=("TPSA", "first"),
            HBD=("HBD", "first"),
            HBA=("HBA", "first"),
            RotBonds=("RotBonds", "first"),
            n_fragments=("n_fragments", "first"),
        )
        .reset_index()
    )
    merged["n_sources"] = merged["sources"].str.count(";") + 1
    merged = merged.sort_values("MW").reset_index(drop=True)
    merged.insert(0, "ID", [f"MERGED-{i:05d}" for i in range(1, len(merged) + 1)])
    merged.to_csv(root / "data/processed/merged_solubility.csv", index=False)

    # Summary by source (raw, before dedup)
    source_summary = []
    for source, sub in raw.groupby("source"):
        source_summary.append(
            {
                "source": source,
                "rows": len(sub),
                "unique_inchikey": sub["InChIKey"].nunique(),
                "mw_median": sub["MW"].median(),
                "mw_p95": sub["MW"].quantile(0.95),
                "logS_median": sub["logS"].median(),
                "logS_min": sub["logS"].min(),
                "logS_max": sub["logS"].max(),
            }
        )
    source_summary = pd.DataFrame(source_summary)
    source_summary.to_csv(root / "results/metrics/merged_source_summary.csv", index=False)

    # Overlap with AqSolDB
    aq_keys = set(
        Chem.MolToInchiKey(Chem.MolFromSmiles(s))
        for s in pd.read_csv(root / "data/processed/aqsoldb_clean.csv")["SMILES"]
        if Chem.MolFromSmiles(s) is not None
    )
    overlap_rows = []
    for source, sub in raw.groupby("source"):
        keys = set(sub["InChIKey"])
        overlap_rows.append(
            {
                "source": source,
                "unique_inchikey": len(keys),
                "overlap_with_AqSolDB": len(keys & aq_keys),
                "new_vs_AqSolDB": len(keys - aq_keys),
            }
        )
    overlap = pd.DataFrame(overlap_rows)
    overlap.to_csv(root / "results/metrics/merged_overlap_with_aqsoldb.csv", index=False)

    # Report
    def md_table(frame: pd.DataFrame) -> str:
        cols = list(frame.columns)
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    src_show = source_summary.copy()
    for col in ["mw_median", "mw_p95", "logS_median", "logS_min", "logS_max"]:
        src_show[col] = src_show[col].map(lambda x: f"{x:.2f}")

    lines = [
        "# Merged solubility dataset report",
        "",
        f"**Merged unique compounds:** {len(merged)} (deduplicated by InChIKey)",
        f"**MW:** median {merged['MW'].median():.1f}, p95 {merged['MW'].quantile(0.95):.1f}, max {merged['MW'].max():.1f}",
        f"**logS:** median {merged['logS'].median():.2f}, range {merged['logS'].min():.2f} to {merged['logS'].max():.2f}",
        f"**MW > 500:** {(merged['MW'] > 500).mean() * 100:.1f}%; **MW > 700:** {(merged['MW'] > 700).mean() * 100:.1f}%",
        "",
        "## Source summary (before deduplication)",
        "",
        md_table(src_show),
        "",
        "## Overlap with AqSolDB",
        "",
        md_table(overlap),
        "",
        "## Notes",
        "",
        "- CASR-1 is the largest contributor (~19.9k). It overlaps heavily with AqSolDB; the union is ~23k unique compounds.",
        "- Biogen is pH 6.8, log10(µg/mL), converted to logS(mol/L).",
        "- ASAP KSOL is kinetic solubility in µM, converted to logS(mol/L).",
        "- BigSolDB is filtered to water at 293-303 K; only ~716 unique aqueous solutes remain.",
        "- Duplicate compounds are merged by InChIKey using the median logS; source provenance is retained in `sources`.",
        "- Extremely low/high logS values outside [-12, 3] were removed.",
        "- **These are still small molecules.** The pilot conjugates (MW 726-977) remain outside the training domain.",
        "",
        "## Public datasets checked",
        "",
        "| Dataset | Size | Access | Suitability |",
        "|---|---|---|---|",
        "| AqSolDB | 9,982 compounds | Harvard Dataverse / GitHub | standard benchmark; small molecules |",
        "| CASR-1 | 19,942 compounds | GitHub `dataset.csv`; paper DOI 10.1002/advs.202511667 | best public expansion; drug-like; room temperature |",
        "| Biogen ADME | 2,173 compounds | HuggingFace / Polaris | high-quality; pH 6.8 |",
        "| ASAP/OpenADMET KSOL | 477 compounds | HuggingFace / Polaris | external test / small fine-tune |",
        "| BigSolDB 2.1 | 112,465 values / 1,525 compounds | HuggingFace / Zenodo | mostly organic solvents; ~716 aqueous solutes at room temp |",
        "| Wiki-pS0 | 3,667 molecules | public | intrinsic solubility; external validation |",
        "| SolCbio3 | 2,740 molecules | Zenodo | intrinsic solubility; external validation |",
        "| OCHEM | ~51k solubility entries | OCHEM | larger but heterogeneous; access/curation required |",
        "",
        "## Conclusion",
        "",
        "- Public data can expand the labeled set from ~10k to ~23k unique compounds, but not to 100k unique aqueous compounds.",
        "- The main problem is not only volume: the conjugates are structurally far from all public small-molecule data.",
        "- The highest-value next data is **conjugate-specific experimental solubility**, not more small molecules.",
        "",
        "## Files",
        "",
        "- `data/processed/merged_solubility.csv`",
        "- `results/metrics/merged_source_summary.csv`",
        "- `results/metrics/merged_overlap_with_aqsoldb.csv`",
    ]
    (root / "reports/merged_dataset_report.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"Merged unique compounds: {len(merged)}")
    print(f"MW median/p95/max: {merged['MW'].median():.1f} / {merged['MW'].quantile(0.95):.1f} / {merged['MW'].max():.1f}")
    print(f"MW > 500: {(merged['MW'] > 500).mean()*100:.1f}%; MW > 700: {(merged['MW'] > 700).mean()*100:.1f}%")
    print("\nSource summary:")
    print(source_summary.to_string(index=False))
    print("\nOverlap:")
    print(overlap.to_string(index=False))
    print("\nWrote reports/merged_dataset_report.md")


if __name__ == "__main__":
    main()
