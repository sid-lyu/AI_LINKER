#!/usr/bin/env python3
"""Last-resort ultra-shrunk library: MSA-2 ester directly on a simple branch.

Schema:
  MSA-2-COOH --ester--> branch OH
  branch OH --carbonate--> SN38 / topotecan 10-OH
  branch NH2 stays free
No PEG spacer, no PEG cap. Only SN38 and topotecan (known active camptothecins).
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
RDLogger.DisableLog("rdApp.*")

import importlib.util
spec = importlib.util.spec_from_file_location("pilot", ROOT / "scripts/05_build_pilot_library.py")
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)

MSA2 = Chem.MolFromSmiles(pilot.MSA2_SMILES)
MSA2_CORE = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
SN38_CORE = Chem.MolFromSmarts(
    "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
)
TWENTY_OH = Chem.MolFromSmarts("[OX2H1][CX4;H0]C(=O)OC")
BAD = [Chem.MolFromSmarts(x) for x in [
    "[CX3]=[CX3]", "[CX4][Cl,Br,I]", "C1OC1", "N=C=O", "C#N", "[N+]=[N-]",
]]

# 1 free NH2 + at least 2 free OH, simple aliphatic.
BRANCHES = [
    "NC(CO)CO", "CC(N)(CO)CO", "CCC(N)(CO)CO", "CCCC(N)(CO)CO",
    "NCC(O)CO", "NCC(O)CCO", "NCC(O)CCCO", "NC(CO)CCO",
    "NC(CO)CCCO", "NC(CO)C(C)CO", "NC(CO)CC(C)CO", "NC(CO)C(O)CO",
    "NC(CO)CC(O)CO", "NC(CO)C(F)(F)CO", "NCC(O)C(C)O",
]
CPT = {
    "104842": "CCC1=C2CN3C(=CC4=C(C3=O)COC(=O)[C@@]4(CC)O)C2=NC5=C1C=C(C=C5)O",
    "60700": "CC[C@@]1(C2=C(COC1=O)C(=O)N3CC4=CC5=C(C=CC(=C5CN(C)C)O)N=C4C3=C2)O",
}


def run(rxn, reactants):
    out = []
    try:
        for t in rxn.RunReactants(reactants):
            m = t[0]
            try:
                Chem.SanitizeMol(m)
                out.append(m)
            except Exception:
                continue
    except Exception:
        return []
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/processed/ultrashrunk_library.csv")
    args = ap.parse_args()
    phosgene = Chem.MolFromSmiles(pilot.PHOSGENE_SMILES)
    seen, rows, attempts = set(), [], 0
    t0 = time.time()
    for br_smi in BRANCHES:
        br = Chem.MolFromSmiles(br_smi)
        step1 = run(pilot.ESTER, (MSA2, br))
        for s1 in step1:
            for cid, csmi in CPT.items():
                cpt = Chem.MolFromSmiles(csmi)
                for s2 in run(pilot.CARBONATE, (cpt, phosgene, s1)):
                    attempts += 1
                    if len(Chem.GetMolFrags(s2)) != 1:
                        continue
                    if not s2.HasSubstructMatch(MSA2_CORE) or not s2.HasSubstructMatch(SN38_CORE):
                        continue
                    if not s2.HasSubstructMatch(TWENTY_OH):
                        continue
                    mw = Descriptors.MolWt(s2)
                    if not (700 <= mw <= 1050):
                        continue
                    if any(s2.HasSubstructMatch(b) for b in BAD if b):
                        continue
                    smi = Chem.MolToSmiles(s2, isomericSmiles=True)
                    if smi in seen:
                        continue
                    seen.add(smi)
                    rows.append({
                        "ID": f"USR-{len(rows):04d}",
                        "SMILES": smi,
                        "msa2": "MSA-2",
                        "msa2_linkage": "ester",
                        "branch": br_smi,
                        "cpt_cid": cid,
                        "MW": mw,
                    })
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / args.out, index=False)
    print(f"attempts: {attempts}; valid unique: {len(df)}; time {time.time()-t0:.1f}s", flush=True)
    if len(df):
        print(df[["MW"]].describe().round(1), flush=True)


if __name__ == "__main__":
    main()
