#!/usr/bin/env python3
"""DEPRECATED — use scripts/37_build_linker_payload_benchmark_v2.py.

This v1 script contains two known provenance errors:
  - MC-beta-glucuronide-MMAE uses CID 179264886 (MW 1059.2); the correct
    Matsuda structure is CID 122647277 (MW 1323.5).
  - The "Val-Cit-PABC-SN38 58-61 mg/mL" row is misattributed; that value belongs
    to mPEG2000-Val-Cit-PABC-SN38 nanoparticle prodrugs 1a/1b.
Keep for audit only; do not regenerate/cite v1.

Build a SMILES-resolved positive/negative linker-payload solubility benchmark.

The literature evidence table contains many rows without machine-readable
structures. This script extracts the subset that can be resolved to a PubChem
structure, so it can be used to:

1. test whether the current solubility models rank known soluble linker-payloads
   above known insoluble ones;
2. provide hard negatives for calibration;
3. quantify what "ALogP alone is insufficient" means for this dataset.

Key source
----------
Matsuda, ACS Omega (PMC13689249): aqueous solubility of 13 linker-payloads.
    soluble: zovodotin 50 mM; APL-1092 30 mM (acetate only);
             Mal-PEG2-GGFG-exatecan 50 mM; Mal-PEG8-VC-PAB-MMAE up to 50 mM;
             CL2A-SN38 >=50 mM.
    insoluble: vedotin (MC-VC-PAB-MMAE), APL-1091, mafodotin, deruxtecan,
               MC-beta-glucuronide-MMAE, MC-beta-glucuronide-exatecan.
Additional:
    EZN-2208 (PEG-Gly-SN38): 400-1000x solubility improvement (relative).
    Val-Cit-PABC-SN38: 58-61 mg/mL (no PubChem CID found; kept as text row).

Outputs
-------
data/processed/literature_linker_payload_benchmark.csv
data/processed/literature_linker_payload_pairs.csv
reports/linker_payload_benchmark.md

Run
---
python scripts/31_build_linker_payload_benchmark.py
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/pubchem_smiles_cache.json"
CACHE.parent.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "AI_LINKER-benchmark/1.0 (academic research)"}

# name, cid, solubility_mM, lower_bound, label, source, notes
ROWS = [
    # Matsuda soluble / highly soluble
    ("zovodotin (MT-VC-ZD2044)", 118937259, 50.0, False, "soluble", "PMC13689249", "50 mM; ALogP 1.38"),
    ("Mal-PEG2-GGFG-exatecan", 118305302, 50.0, False, "soluble", "PMC13689249", "50 mM; PEG2"),
    ("Mal-PEG8-VC-PAB-MMAE", 146026004, 50.0, False, "soluble", "PMC13689249", "up to 50 mM; PEG8"),
    ("CL2A-SN38", 89983570, 50.0, True, "soluble", "PMC13689249", ">=50 mM; PEG + pH-sensitive carbonate"),
    # Matsuda insoluble
    ("vedotin (MC-VC-PAB-MMAE)", 46944733, None, False, "insoluble", "PMC13689249", "insoluble; ALogP 4.79"),
    ("APL-1091 (MC-EXO-EEVC-MMAE)", 169684767, None, False, "insoluble", "PMC13689249", "insoluble; ALogP 2.22"),
    ("mafodotin (MC-MMAF)", 56949327, None, False, "insoluble", "PMC13689249", "insoluble; ALogP 4.31"),
    ("deruxtecan (MC-GGFG-DXd)", 118305111, None, False, "insoluble", "PMC13689249", "insoluble; ALogP 0.29"),
    # Conditional: soluble only in acetate / not in water
    ("APL-1092 (MC-EXO-EEVC-exatecan)", 176419278, 30.0, False, "conditional", "PMC13689249", "30 mM in acetate only; not in water"),
    ("MC-beta-glucuronide-MMAE", 179264886, None, False, "conditional", "PMC13689249", "insoluble in water/PBS; soluble in acetate"),
    # Relative / no absolute value
    ("EZN-2208 (PEG-Gly-SN38)", 59443782, None, False, "soluble_relative", "EZN-2208", "400-1000x solubility improvement; no absolute mM"),
]

# Text-only rows that could not be resolved to a PubChem CID.
TEXT_ROWS = [
    ("Val-Cit-PABC-SN38", None, 58.0, True, "soluble", "10.1021/acs.bioconjchem.6b00099",
     "58-61 mg/mL; >19,000-fold enhancement"),
]


def load_cache() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text())
    return {}


def save_cache(cache: dict) -> None:
    CACHE.write_text(json.dumps(cache, indent=2))


def pubchem_smiles(cid: int, cache: dict) -> dict:
    key = str(cid)
    if key in cache:
        return cache[key]
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/"
        "CanonicalSMILES,IsomericSMILES,MolecularFormula,MolecularWeight/JSON"
    )
    for attempt in range(4):
        try:
            r = requests.get(url, headers=HEADERS, timeout=30)
            if r.status_code == 200:
                p = r.json()["PropertyTable"]["Properties"][0]
                out = {
                    "smiles": p.get("SMILES") or p.get("ConnectivitySMILES") or "",
                    "formula": p.get("MolecularFormula", ""),
                    "mw_pubchem": p.get("MolecularWeight", ""),
                }
                cache[key] = out
                save_cache(cache)
                return out
        except Exception:  # noqa: BLE001
            pass
        time.sleep(1.0 * (attempt + 1))
    return {"smiles": "", "formula": "", "mw_pubchem": ""}


def descriptors(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {}
    return {
        "MW": Descriptors.MolWt(mol),
        "cLogP": Crippen.MolLogP(mol),
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "RotBonds": Lipinski.NumRotatableBonds(mol),
        "Rings": rdMolDescriptors.CalcNumRings(mol),
        "AromaticRings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "FractionCSP3": rdMolDescriptors.CalcFractionCSP3(mol),
        "n_ether": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OD2]([#6])[#6]"))),
        "n_amide": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX3](=[OX1])"))),
        "n_ester": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CX3](=[OX1])"))),
        "n_carboxyl": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]"))),
        "n_sulfonamide": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3]"))),
        "n_hydroxyl": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H]"))),
        "formal_charge": Chem.GetFormalCharge(mol),
        "n_PEG_like": len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H0]-[CH2]-[CH2]-[OX2H0]"))),
    }


def main() -> None:
    cache = load_cache()
    rows = []
    for name, cid, mm, lower, label, source, notes in ROWS:
        info = pubchem_smiles(cid, cache)
        smiles = info["smiles"]
        rec = {
            "name": name,
            "cid": cid,
            "smiles": smiles,
            "formula": info["formula"],
            "mw_pubchem": info["mw_pubchem"],
            "solubility_mM": mm,
            "lower_bound": lower,
            "label": label,
            "source_id": source,
            "notes": notes,
        }
        rec.update(descriptors(smiles) if smiles else {})
        rows.append(rec)
    for name, cid, mm, lower, label, source, notes in TEXT_ROWS:
        rows.append({
            "name": name, "cid": cid, "smiles": "", "formula": "", "mw_pubchem": "",
            "solubility_mM": mm, "lower_bound": lower, "label": label,
            "source_id": source, "notes": notes,
        })
    df = pd.DataFrame(rows)
    df["logS_measured"] = np.where(df["solubility_mM"].notna(), np.log10(df["solubility_mM"] / 1000.0), np.nan)
    df.to_csv(ROOT / "data/processed/literature_linker_payload_benchmark.csv", index=False)

    # Pairwise benchmark: every soluble vs every insoluble compound.
    sol = df[df["label"] == "soluble"]
    ins = df[df["label"] == "insoluble"]
    pairs = []
    for _, a in sol.iterrows():
        for _, b in ins.iterrows():
            pairs.append({
                "soluble": a["name"], "insoluble": b["name"],
                "soluble_cid": a["cid"], "insoluble_cid": b["cid"],
            })
    pd.DataFrame(pairs).to_csv(ROOT / "data/processed/literature_linker_payload_pairs.csv", index=False)

    lines = [
        "# Linker-payload solubility benchmark",
        "",
        "SMILES-resolved positive/negative linker-payloads from the literature. "
        "This is a **retrospective benchmark**, not a training set.",
        "",
        f"- Compounds: **{len(df)}**; with SMILES: **{df['smiles'].astype(bool).sum()}**",
        f"- Soluble: {(df['label'] == 'soluble').sum()}; insoluble: {(df['label'] == 'insoluble').sum()}; "
        f"conditional: {(df['label'] == 'conditional').sum()}; relative: {(df['label'] == 'soluble_relative').sum()}",
        f"- Soluble/insoluble pairs: **{len(pairs)}**",
        "",
        "## Rows",
        "",
        "| name | label | solubility | MW | cLogP | TPSA | n_PEG_like | n_amide |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df.iterrows():
        if r["label"] == "soluble_relative":
            sol_txt = "400–1000x (relative)"
        elif r["label"] == "conditional":
            sol_txt = "acetate only" if pd.isna(r["solubility_mM"]) else f"{r['solubility_mM']:g} mM (acetate)"
        elif pd.isna(r["solubility_mM"]):
            sol_txt = "insoluble"
        else:
            sol_txt = f"{r['solubility_mM']:g} mM"
        if r["lower_bound"] and r["label"] == "soluble":
            sol_txt = ">=" + sol_txt
        lines.append(
            f"| {r['name']} | {r['label']} | {sol_txt} | "
            f"{r.get('MW', float('nan')):.0f} | {r.get('cLogP', float('nan')):.2f} | "
            f"{r.get('TPSA', float('nan')):.0f} | {r.get('n_PEG_like', 0)} | {r.get('n_amide', 0)} |"
        )
    lines += [
        "",
        "## Why this matters",
        "",
        "- The benchmark contains both **positive** (soluble) and **negative** (insoluble) linker-payloads.",
        "- ALogP alone cannot separate them (deruxtecan cLogP 0.29 is insoluble; vedotin 4.79 is insoluble; zovodotin 1.38 is soluble).",
        "- It can be used to test model ranking (AUC / pairwise accuracy) and to calibrate a solubility decision threshold.",
        "",
        "## Files",
        "",
        "- `data/processed/literature_linker_payload_benchmark.csv`",
        "- `data/processed/literature_linker_payload_pairs.csv`",
    ]
    (ROOT / "reports/linker_payload_benchmark.md").write_text("\n".join(lines), encoding="utf-8")
    print(df[["name", "label", "solubility_mM", "smiles"]].to_string(index=False))
    print(f"Wrote {len(df)} rows, {len(pairs)} pairs")


if __name__ == "__main__":
    main()
