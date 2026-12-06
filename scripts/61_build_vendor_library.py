#!/usr/bin/env python3
"""Build a pilot vendor-sourced MSA-2–SN38 library from Enamine/PubChem linkers.

Step 2 of the public-data plan: replace hand-drawn fragments with real vendor
building blocks. The building blocks are Enamine-source compounds retrieved
from PubChem (vendor catalog proxy; stock status not independently verified).
Only A architecture (MSA-2 amide + SN38 carbonate) is built.

Outputs: data/processed/vendor_conjugates.csv
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
RDLogger.DisableLog("rdApp.*")

spec = importlib.util.spec_from_file_location("pilot", ROOT / "scripts/05_build_pilot_library.py")
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)


def main() -> None:
    frames = []
    for f in ["data/processed/vendor_linkers_clean.csv",
              "data/processed/vendor_linkers_piperazine.csv"]:
        p = ROOT / f
        if p.exists():
            frames.append(pd.read_csv(p))
    link = pd.concat(frames, ignore_index=True).drop_duplicates("SMILES")
    # Remove obviously reactive / interfering groups.
    bad = [
        "[CX3]=[CX3]", "[CX4][Cl,Br,I]", "S(=O)(=O)F", "C1OC1", "N=C=O",
        "C#N", "[N+]=[N-]", "C(=O)Cl", "[OX2H][OX2H]",
    ]
    bad_m = [Chem.MolFromSmarts(x) for x in bad]
    rows = []
    for _, r in link.iterrows():
        mol = Chem.MolFromSmiles(str(r.SMILES))
        if mol is None:
            continue
        if any(m is not None and mol.HasSubstructMatch(m) for m in bad_m):
            continue
        rows.append((str(r.CID), Chem.MolToSmiles(mol)))
    link = pd.DataFrame(rows, columns=["CID", "SMILES"]).drop_duplicates("SMILES")
    print("vendor linkers after reactive filter:", len(link), flush=True)

    msa2 = Chem.MolFromSmiles(pilot.MSA2_SMILES)
    sn38 = Chem.MolFromSmiles(pilot.SN38_SMILES)
    phosgene = Chem.MolFromSmiles(pilot.PHOSGENE_SMILES)
    msa2_core = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
    sn38_core = Chem.MolFromSmarts(
        "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
    )

    records = []
    seen = set()
    for _, r in link.iterrows():
        lmol = Chem.MolFromSmiles(r.SMILES)
        for inter in pilot.run_reaction(pilot.AMIDE, (msa2, lmol)):
            for prod in pilot.run_reaction(pilot.CARBONATE, (sn38, phosgene, inter)):
                if prod is None or len(Chem.GetMolFrags(prod)) != 1:
                    continue
                if not prod.HasSubstructMatch(msa2_core) or not prod.HasSubstructMatch(sn38_core):
                    continue
                mw = pilot.Descriptors.MolWt(prod)
                if not (600.0 <= mw <= 1300.0):
                    continue
                smi = Chem.MolToSmiles(prod, isomericSmiles=True)
                if smi in seen:
                    continue
                seen.add(smi)
                rec = {
                    "SMILES": smi,
                    "architecture": "A_amide_carbonate",
                    "linker": r.SMILES,
                    "vendor_CID": r.CID,
                    "msa2_linkage": "amide",
                    "sn38_linkage": "carbonate",
                    "trigger": "carbonate",
                    "lactonization_risk": False,
                }
                rec.update(pilot.properties(prod))
                records.append(rec)
    df = pd.DataFrame(records)
    df.insert(0, "ID", [f"VEND-{i:05d}" for i in range(len(df))])
    out = ROOT / "data/processed/vendor_conjugates.csv"
    df.to_csv(out, index=False)
    print(f"vendor conjugates: {len(df)} -> {out}", flush=True)
    if len(df):
        print(df[["MW", "cLogP", "TPSA", "RotBonds", "SAscore"]].describe().round(2), flush=True)


if __name__ == "__main__":
    main()
