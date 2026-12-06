#!/usr/bin/env python3
"""Shrunk branched library: no PEG cap, short PEG, simple branch.

Schema:
  MSA-2-COOH --ester--> HO-PEG-COOH --amide--> branch NH2
  branch OH --carbonate--> camptothecin 10-OH
  remaining branch OH stays free (no PEG cap).

Goal: MW ~900-1,200, RotBonds < 30, SA < 5.5; retain camptothecin 20-OH.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import pandas as pd
import requests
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

MSA2 = Chem.MolFromSmiles(pilot.MSA2_SMILES)
MSA2_CORE = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
SN38_CORE = Chem.MolFromSmarts(
    "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
)
TWENTY_OH = Chem.MolFromSmarts("[OX2H1][CX4;H0]C(=O)OC")
BAD = [Chem.MolFromSmarts(x) for x in [
    "[CX3]=[CX3]", "[CX4][Cl,Br,I]", "C1OC1", "N=C=O", "C#N", "[N+]=[N-]",
]]

PEG_DIACIDS = [
    "OCCOCC(=O)O", "OCCOCCOCC(=O)O", "OCCOCCOCCOCC(=O)O",
    "OCCOCCC(=O)O", "OCCOCCOCCC(=O)O", "OCCOCCOCCOCCC(=O)O",
    "OCCCOCC(=O)O", "OCCCOCCOCC(=O)O", "OCCOCCOCCOCCOCC(=O)O",
    "OCCCC(=O)O", "OCCCCCC(=O)O", "OCCOCCCC(=O)O",
    "OCCCOCCC(=O)O", "OCCOCCOCCCC(=O)O", "OCCCOCCOCCC(=O)O",
    "OCCOCCOCCOCCCC(=O)O", "OCCCCCOCC(=O)O", "OCCOCCOCCOCCOCCC(=O)O",
    "OCCCOCCOCCOCC(=O)O", "OCCOCCOCCOCCOCCOCC(=O)O",
]
BRANCHES = [
    "NC(CO)CO", "CC(N)(CO)CO", "CCC(N)(CO)CO", "NCC(O)CO",
    "NC(CO)CCO", "NC(CO)CCCO", "NC(CO)C(C)CO", "NC(CO)C(O)CO",
    "NC(CO)CC(O)CO", "NC(CO)(CO)CO", "CCCC(N)(CO)CO",
    "NCC(O)CCO", "NCC(O)CCCO", "NC(CO)C(F)(F)CO", "NC(CO)CC(C)CO",
]
KNOWN_CPT = {104842: "SN38", 60700: "topotecan"}


def pick_diverse(rows, n):
    by = {}
    for r in rows:
        by.setdefault(r[3], []).append(r)
    out = []
    for scaf in sorted(by):
        out.append(sorted(by[scaf], key=lambda x: x[2])[0])
        if len(out) >= n:
            break
    return out[:n]


def load_cpt(n=10):
    d = json.load(open("/tmp/pubchem_overlap.json"))
    phenol = Chem.MolFromSmarts("[OX2H1]c")
    rows, known = [], set()
    for cid in KNOWN_CPT:
        s = d["sn38_smiles"].get(str(cid))
        if not s:
            u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES/JSON"
            s = requests.get(u, timeout=60).json()["PropertyTable"]["Properties"][0]["SMILES"]
        m = Chem.MolFromSmiles(s)
        if m and m.HasSubstructMatch(phenol):
            rows.append((str(cid), s, Descriptors.MolWt(m), MurckoScaffold.MurckoScaffoldSmiles(mol=m)))
            known.add(str(cid))
    rest = []
    for cid, s in d["sn38_smiles"].items():
        if str(cid) in known:
            continue
        m = Chem.MolFromSmiles(s) if s else None
        if not m or any(m.HasSubstructMatch(b) for b in BAD if b):
            continue
        if not m.HasSubstructMatch(phenol):
            continue
        mw = Descriptors.MolWt(m)
        if 300 <= mw <= 550:
            rest.append((cid, s, mw, MurckoScaffold.MurckoScaffoldSmiles(mol=m)))
    return rows + pick_diverse(rest, max(0, n - len(rows)))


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
    ap.add_argument("--max-valid", type=int, default=100000)
    ap.add_argument("--out", default="data/processed/shrunk_branched_library.csv")
    args = ap.parse_args()

    cpts = load_cpt(10)
    print(f"CPT payloads: {len(cpts)}", flush=True)
    phosgene = Chem.MolFromSmiles(pilot.PHOSGENE_SMILES)
    seen, rows, attempts = set(), [], 0
    t0 = time.time()
    for peg_smi in PEG_DIACIDS:
        peg = Chem.MolFromSmiles(peg_smi)
        step1 = run(pilot.ESTER, (MSA2, peg))
        for s1 in step1:
            for br_smi in BRANCHES:
                br = Chem.MolFromSmiles(br_smi)
                step2 = run(pilot.AMIDE, (s1, br))
                for s2 in step2:
                    for ccid, csmi, _, _ in cpts:
                        cpt = Chem.MolFromSmiles(csmi)
                        for s3 in run(pilot.CARBONATE, (cpt, phosgene, s2)):
                            attempts += 1
                            if len(Chem.GetMolFrags(s3)) != 1:
                                continue
                            if not s3.HasSubstructMatch(MSA2_CORE) or not s3.HasSubstructMatch(SN38_CORE):
                                continue
                            if not s3.HasSubstructMatch(TWENTY_OH):
                                continue
                            mw = Descriptors.MolWt(s3)
                            if not (800 <= mw <= 1250):
                                continue
                            if any(s3.HasSubstructMatch(b) for b in BAD if b):
                                continue
                            smi = Chem.MolToSmiles(s3, isomericSmiles=True)
                            if smi in seen:
                                continue
                            seen.add(smi)
                            rows.append({
                                "ID": f"SBR-{len(rows):06d}",
                                "SMILES": smi,
                                "msa2": "MSA-2",
                                "msa2_linkage": "ester",
                                "peg_acid": peg_smi,
                                "branch": br_smi,
                                "cpt_cid": ccid,
                                "MW": mw,
                            })
                            if len(rows) >= args.max_valid:
                                break
                        if len(rows) >= args.max_valid:
                            break
                    if len(rows) >= args.max_valid:
                        break
                if len(rows) >= args.max_valid:
                    break
            if len(rows) >= args.max_valid:
                break
        if len(rows) >= args.max_valid:
            break
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / args.out, index=False)
    print(f"attempts: {attempts}; valid unique: {len(df)}; time {time.time()-t0:.1f}s", flush=True)
    if len(df):
        print(df[["MW"]].describe().round(1), flush=True)


if __name__ == "__main__":
    main()
