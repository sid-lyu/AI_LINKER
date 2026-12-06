#!/usr/bin/env python3
"""Build an expanded combinatorial MSA-2–linker–SN38 library.

This is the "candidate universe" for the recall–rank cascade.  It extends the
207-compound pilot library by combining two bivalent spacer fragments between
the two terminal handles of each linker class.

Linker classes / architectures
------------------------------
A  MSA-2 amide   – amino alcohol – carbonate – SN38 (10-OH)
B  MSA-2 ester   – diol          – carbonate – SN38
C  MSA-2 amide   – amino acid    – ester     – SN38
D  MSA-2 ester   – hydroxy acid  – ester     – SN38
E  MSA-2 amide   – diamine       – carbamate – SN38
F  MSA-2 ester   – amino alcohol – carbamate – SN38

The library is virtual.  Carbonate/carbamate steps use phosgene as a virtual
carbonyl source; benchtop chemistry would use p-nitrophenyl carbonate or CDI.

Outputs:
    data/processed/expanded_conjugates.csv
    data/processed/expanded_library_summary.json

Run:
    python scripts/10_build_expanded_library.py
"""

from __future__ import annotations

import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
try:
    import sascorer
except Exception:  # pragma: no cover - optional
    sascorer = None

MSA2_SMILES = "COC1=C(C=C2C(=C1)C=C(S2)C(=O)CCC(=O)O)OC"
SN38_SMILES = "CCC1=C2CN3C(=CC4=C(C3=O)COC(=O)[C@@]4(CC)O)C2=NC5=C1C=C(C=C5)O"
PHOSGENE_SMILES = "O=C(Cl)Cl"

MSA2_CORE = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
SN38_CORE = Chem.MolFromSmarts(
    "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
)

AMIDE = AllChem.ReactionFromSmarts(
    "[C:1](=[O:2])([O;H1:3])[#6:4].[N;H2,H1:5][#6:6]"
    ">>[C:1](=[O:2])([N:5][#6:6])[#6:4].[OH2:3]"
)
ESTER = AllChem.ReactionFromSmarts(
    "[C:1](=[O:2])([O;H1:3])[#6:4].[O;H1:5][#6:6]"
    ">>[C:1](=[O:2])([O:5][#6:6])[#6:4].[OH2:3]"
)
CARBONATE = AllChem.ReactionFromSmarts(
    "[c:1][OX2H1:2].[C:3](=[O:4])(Cl)Cl.[OX2H1:5][#6:6]"
    ">>[c:1][O:2][C:3](=[O:4])[O:5][#6:6]"
)
PHENOL_ESTER = AllChem.ReactionFromSmarts(
    "[c:1][OX2H1:2].[C:3](=[O:4])([O;H1:5])[#6:6]"
    ">>[c:1][O:2][C:3](=[O:4])[#6:6].[OH2:5]"
)
CARBAMATE = AllChem.ReactionFromSmarts(
    "[c:1][OX2H1:2].[C:3](=[O:4])(Cl)Cl.[N;H2,H1:5][#6:6]"
    ">>[c:1][O:2][C:3](=[O:4])[N:5][#6:6]"
)

# Bivalent spacer fragments.  Each fragment starts and ends with carbon so
# that simple concatenation gives a chemically valid chain.  Internal reactive
# groups (free NH2/OH/COOH) are deliberately avoided to keep the linker
# handles unambiguous.
FRAGMENTS = [
    "CC",
    "CCC",
    "CCCC",
    "CCCCC",
    "CCCCCC",
    "COC",
    "CCOC",
    "CCOCC",
    "CCOCCOC",
    "CCOCCOCCOC",
    "CCN(C)CC",
    "CCN(CC)CC",
    "CCN1CCN(CC1)CC",
    "CCSCC",
    "CCS(=O)(=O)CC",
    "CC(=O)NCC",
    "CC(=O)OCC",
    "Cc1ccc(cc1)C",
    "Cc1ccc(cc1)OC",
    "Cc1ccc(cc1)OCC",
    "C1CCCCC1",
    "C1CCN(CC1)",
    "C1CCOCC1",
    "CC(F)(F)CC",
    "Cc1ccncc1",
    "Cc1ccsc1",
    "Cc1ccoc1",
    "CC(C)CC",
    "CC(CC)CC",
    "CCc1ccc(cc1)CC",
]


def build_linker_set(prefix: str, suffix: str) -> list[str]:
    """Combine every pair of spacer fragments between two terminal handles."""
    linkers = set()
    for f1 in FRAGMENTS:
        for f2 in FRAGMENTS:
            smi = f"{prefix}{f1}{f2}{suffix}"
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                linkers.add(Chem.MolToSmiles(mol, isomericSmiles=True))
    return sorted(linkers)


def run_reaction(rxn, reactants):
    products = []
    try:
        for product_tuple in rxn.RunReactants(reactants):
            mol = product_tuple[0]
            try:
                Chem.SanitizeMol(mol)
            except Exception:
                continue
            products.append(mol)
    except Exception:
        return []
    return products


def properties(mol) -> dict:
    sa = float(sascorer.calculateScore(mol)) if sascorer is not None else float("nan")
    synth = max(0.0, min(1.0, (10.0 - sa) / 9.0)) if np.isfinite(sa) else 0.5
    return {
        "MW": float(Descriptors.MolWt(mol)),
        "cLogP": float(Crippen.MolLogP(mol)),
        "TPSA": float(rdMolDescriptors.CalcTPSA(mol)),
        "HBD": int(rdMolDescriptors.CalcNumHBD(mol)),
        "HBA": int(rdMolDescriptors.CalcNumHBA(mol)),
        "RotBonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "Rings": int(rdMolDescriptors.CalcNumRings(mol)),
        "AromaticRings": int(rdMolDescriptors.CalcNumAromaticRings(mol)),
        "Heteroatoms": int(rdMolDescriptors.CalcNumHeteroatoms(mol)),
        "HeavyAtoms": int(mol.GetNumHeavyAtoms()),
        "FractionCSP3": float(rdMolDescriptors.CalcFractionCSP3(mol)),
        "SAscore": sa,
        "synth_score": synth,
    }


def main() -> None:
    t0 = time.time()
    root = Path(".")
    outdir = root / "data/processed"
    outdir.mkdir(parents=True, exist_ok=True)

    msa2 = Chem.MolFromSmiles(MSA2_SMILES)
    sn38 = Chem.MolFromSmiles(SN38_SMILES)
    phosgene = Chem.MolFromSmiles(PHOSGENE_SMILES)
    if msa2 is None or sn38 is None or phosgene is None:
        raise ValueError("Failed to parse one of the core structures")

    linker_sets = {
        "amino_alcohol": build_linker_set("N", "O"),
        "diol": build_linker_set("O", "O"),
        "amino_acid": build_linker_set("N", "C(=O)O"),
        "hydroxy_acid": build_linker_set("O", "C(=O)O"),
        "diamine": build_linker_set("N", "N"),
    }
    for name, values in linker_sets.items():
        print(f"{name}: {len(values)} unique linkers")

    linker_cache = {
        name: [(smi, Chem.MolFromSmiles(smi)) for smi in values]
        for name, values in linker_sets.items()
    }

    records = []
    seen = set()
    counters = Counter()

    def add_product(mol, architecture, linker_smiles, msa2_linkage, sn38_linkage, trigger):
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            counters["reject_fragments"] += 1
            return
        if not mol.HasSubstructMatch(MSA2_CORE) or not mol.HasSubstructMatch(SN38_CORE):
            counters["reject_core"] += 1
            return
        mw = float(Descriptors.MolWt(mol))
        if not (600.0 <= mw <= 2000.0):
            counters["reject_mw"] += 1
            return
        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        if smi in seen:
            counters["reject_duplicate"] += 1
            return
        seen.add(smi)
        rec = {
            "SMILES": smi,
            "architecture": architecture,
            "linker": linker_smiles,
            "msa2_linkage": msa2_linkage,
            "sn38_linkage": sn38_linkage,
            "trigger": trigger,
            "lactonization_risk": bool(msa2_linkage == "ester"),
        }
        rec.update(properties(mol))
        records.append(rec)
        counters[f"product_{architecture}"] += 1

    # A: amide + carbonate
    for linker_smi, linker_mol in linker_cache["amino_alcohol"]:
        for inter in run_reaction(AMIDE, (msa2, linker_mol)):
            for prod in run_reaction(CARBONATE, (sn38, phosgene, inter)):
                add_product(prod, "A_amide_carbonate", linker_smi, "amide", "carbonate", "carbonate")

    # B: ester + carbonate
    for linker_smi, linker_mol in linker_cache["diol"]:
        for inter in run_reaction(ESTER, (msa2, linker_mol)):
            for prod in run_reaction(CARBONATE, (sn38, phosgene, inter)):
                add_product(prod, "B_ester_carbonate", linker_smi, "ester", "carbonate", "carbonate")

    # C: amide + phenol ester
    for linker_smi, linker_mol in linker_cache["amino_acid"]:
        for inter in run_reaction(AMIDE, (msa2, linker_mol)):
            for prod in run_reaction(PHENOL_ESTER, (sn38, inter)):
                add_product(prod, "C_amide_ester", linker_smi, "amide", "ester", "ester")

    # D: ester + phenol ester
    for linker_smi, linker_mol in linker_cache["hydroxy_acid"]:
        for inter in run_reaction(ESTER, (msa2, linker_mol)):
            for prod in run_reaction(PHENOL_ESTER, (sn38, inter)):
                add_product(prod, "D_ester_ester", linker_smi, "ester", "ester", "ester")

    # E: amide + carbamate
    for linker_smi, linker_mol in linker_cache["diamine"]:
        for inter in run_reaction(AMIDE, (msa2, linker_mol)):
            for prod in run_reaction(CARBAMATE, (sn38, phosgene, inter)):
                add_product(prod, "E_amide_carbamate", linker_smi, "amide", "carbamate", "carbamate")

    # F: ester + carbamate
    for linker_smi, linker_mol in linker_cache["amino_alcohol"]:
        for inter in run_reaction(ESTER, (msa2, linker_mol)):
            for prod in run_reaction(CARBAMATE, (sn38, phosgene, inter)):
                add_product(prod, "F_ester_carbamate", linker_smi, "ester", "carbamate", "carbamate")

    df = pd.DataFrame(records)
    df = df.sort_values(["architecture", "linker", "SMILES"]).reset_index(drop=True)
    df.insert(0, "ID", [f"EXP-{i:05d}" for i in range(1, len(df) + 1)])

    csv_path = outdir / "expanded_conjugates.csv"
    df.to_csv(csv_path, index=False)

    summary = {
        "n_fragments": len(FRAGMENTS),
        "n_linkers": {k: len(v) for k, v in linker_sets.items()},
        "n_conjugates": int(len(df)),
        "architecture_counts": {k: int(v) for k, v in df["architecture"].value_counts().items()},
        "reaction_counts": dict(counters),
        "mw_range": [float(df["MW"].min()), float(df["MW"].max())] if len(df) else None,
        "clogp_range": [float(df["cLogP"].min()), float(df["cLogP"].max())] if len(df) else None,
        "tpsa_range": [float(df["TPSA"].min()), float(df["TPSA"].max())] if len(df) else None,
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    (outdir / "expanded_library_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    print("\nExpanded library summary")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"\nWrote {csv_path}")


if __name__ == "__main__":
    main()
