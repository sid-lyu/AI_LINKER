#!/usr/bin/env python3
"""Pilot enumerator for branched MSA-2-like × camptothecin-like dual prodrugs.

Schema:
  MSA-2-like acid --amide--> amino-acid spacer --amide--> branch amine
  branch OH --carbonate--> camptothecin-like phenol
  remaining branch OH --ether--> PEG bromide

This is a chemistry-validity / scale pilot, not a final library.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
RDLogger.DisableLog("rdApp.*")

import importlib.util
spec = importlib.util.spec_from_file_location("pilot", ROOT / "scripts/05_build_pilot_library.py")
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)

ETHER = pilot.AllChem.ReactionFromSmarts(
    "[OX2H1:1][#6:2].[CX4:3][Br:4]>>[OX2:1]([#6:2])[CX4:3]"
)

BRANCHES = [
    "NC(CO)CO",                 # serinol
    "NC(CO)(CO)CO",             # Tris
    "CC(N)(CO)CO",
    "CCC(N)(CO)CO",
    "NCC(O)CO",
    "NC(CO)CCO",
    "NC(CO)CCCO",
    "NC(CO)C(C)CO",
    "NC(CO)C(O)CO",
    "NC(CO)CC(O)CO",
]

AMINO_ACIDS = [
    "NCC(=O)O", "NC(C)C(=O)O", "NC(C(C)C)C(=O)O", "NC(CC(C)C)C(=O)O",
    "NC(C(C)CC)C(=O)O", "NC(Cc1ccccc1)C(=O)O", "N1CCCC1C(=O)O",
    "NC(CC(=O)N)C(=O)O", "NC(CCC(=O)N)C(=O)O", "NC(CCSC)C(=O)O",
]

PEG_BR = [
    "COCCBr", "COCCOCCBr", "COCCOCCOCCBr", "COCCOCCOCCOCCBr",
    "COCCOCCOCCOCCOCCBr", "CCOCCOCCBr", "CCCOCCOCCBr",
    "COCCOCCOCCCBr", "CCOCCOCCOCCBr", "COCCOCCOCCOCCCBr",
]

BAD = [Chem.MolFromSmarts(x) for x in [
    "[CX3]=[CX3]", "[CX4][Cl,Br,I]", "C1OC1", "N=C=O", "C#N", "[N+]=[N-]",
]]
MSA2_CORE = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
SN38_CORE = Chem.MolFromSmarts(
    "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
)


def pick_diverse(rows, n):
    """Pick one molecule per Murcko scaffold, then fill by MW."""
    by = {}
    for r in rows:
        by.setdefault(r[3], []).append(r)
    out = []
    for scaf in sorted(by):
        out.append(sorted(by[scaf], key=lambda x: x[2])[0])
        if len(out) >= n:
            break
    return out[:n]


def load_payloads():
    d = json.load(open("/tmp/pubchem_overlap.json"))
    acid = Chem.MolFromSmarts("C(=O)[OX2H1]")
    phenol = Chem.MolFromSmarts("[OX2H1]c")
    msa, cpt = [], []
    for cid, s in d["msa2_smiles"].items():
        m = Chem.MolFromSmiles(s) if s else None
        if not m or any(m.HasSubstructMatch(b) for b in BAD if b):
            continue
        if not m.HasSubstructMatch(acid):
            continue
        mw = Descriptors.MolWt(m)
        if 250 <= mw <= 500:
            msa.append((cid, s, mw, MurckoScaffold.MurckoScaffoldSmiles(mol=m)))
    for cid, s in d["sn38_smiles"].items():
        m = Chem.MolFromSmiles(s) if s else None
        if not m or any(m.HasSubstructMatch(b) for b in BAD if b):
            continue
        if not m.HasSubstructMatch(phenol):
            continue
        mw = Descriptors.MolWt(m)
        if 300 <= mw <= 550:
            cpt.append((cid, s, mw, MurckoScaffold.MurckoScaffoldSmiles(mol=m)))
    return pick_diverse(msa, 20), pick_diverse(cpt, 20)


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
    ap.add_argument("--max-combos", type=int, default=200)
    ap.add_argument("--out", default="data/processed/branched_pilot.csv")
    args = ap.parse_args()

    msa, cpt = load_payloads()
    print(f"MSA-like payloads: {len(msa)}; CPT-like payloads: {len(cpt)}", flush=True)
    phosgene = Chem.MolFromSmiles(pilot.PHOSGENE_SMILES)
    t0 = time.time()
    seen, rows = set(), []
    combos = 0
    for mcid, msmi, _, _ in msa:
        msa_mol = Chem.MolFromSmiles(msmi)
        for acid_smi in AMINO_ACIDS:
            aa = Chem.MolFromSmiles(acid_smi)
            step1 = run(pilot.AMIDE, (msa_mol, aa))
            if not step1:
                continue
            for s1 in step1:
                for br_smi in BRANCHES:
                    br = Chem.MolFromSmiles(br_smi)
                    step2 = run(pilot.AMIDE, (s1, br))
                    if not step2:
                        continue
                    for s2 in step2:
                        for ccid, csmi, _, _ in cpt:
                            cpt_mol = Chem.MolFromSmiles(csmi)
                            step3 = run(pilot.CARBONATE, (cpt_mol, phosgene, s2))
                            if not step3:
                                continue
                            for s3 in step3:
                                for peg_smi in PEG_BR:
                                    peg = Chem.MolFromSmiles(peg_smi)
                                    step4 = run(ETHER, (s3, peg))
                                    for s4 in step4:
                                        combos += 1
                                        if len(Chem.GetMolFrags(s4)) != 1:
                                            continue
                                        if not s4.HasSubstructMatch(MSA2_CORE) or not s4.HasSubstructMatch(SN38_CORE):
                                            continue
                                        mw = Descriptors.MolWt(s4)
                                        if not (700 <= mw <= 1300):
                                            continue
                                        if any(s4.HasSubstructMatch(b) for b in BAD if b):
                                            continue
                                        smi = Chem.MolToSmiles(s4, isomericSmiles=True)
                                        if smi in seen:
                                            continue
                                        seen.add(smi)
                                        rows.append({
                                            "ID": f"BR-{len(rows):07d}",
                                            "SMILES": smi,
                                            "msa2_cid": mcid,
                                            "cpt_cid": ccid,
                                            "amino_acid": acid_smi,
                                            "branch": br_smi,
                                            "peg_br": peg_smi,
                                            "MW": mw,
                                        })
                                        if len(rows) >= args.max_combos:
                                            break
                                    if len(rows) >= args.max_combos:
                                        break
                                if len(rows) >= args.max_combos:
                                    break
                            if len(rows) >= args.max_combos:
                                break
                        if len(rows) >= args.max_combos:
                            break
                    if len(rows) >= args.max_combos:
                        break
                if len(rows) >= args.max_combos:
                    break
            if len(rows) >= args.max_combos:
                break
        if len(rows) >= args.max_combos:
            break

    df = pd.DataFrame(rows)
    df.to_csv(ROOT / args.out, index=False)
    print(f"combos run: {combos}; valid unique: {len(df)}; time {time.time()-t0:.1f}s", flush=True)
    if len(df):
        print(df[["MW"]].describe().round(1), flush=True)


if __name__ == "__main__":
    main()
