#!/usr/bin/env python3
"""Focused branched library with a cleavable MSA-2 ester arm.

Schema (STING-activity-preserving):
  MSA-2-COOH --ester--> HO-PEG-COOH --amide--> branch NH2
  branch OH --carbonate--> camptothecin-like phenol
  remaining branch OH --ether--> PEG bromide

The MSA-2 carboxyl is NOT converted to a stable amide; it is an ester prodrug
that can hydrolyze back to free MSA-2. Every candidate is flagged for a release
assay.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import requests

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

MSA2 = Chem.MolFromSmiles(pilot.MSA2_SMILES)
MSA2_CORE = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
SN38_CORE = Chem.MolFromSmarts(
    "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
)
BAD = [Chem.MolFromSmarts(x) for x in [
    "[CX3]=[CX3]", "[CX4][Cl,Br,I]", "C1OC1", "N=C=O", "C#N", "[N+]=[N-]",
]]

# HO-PEG-COOH: one OH for the MSA-2 ester, one COOH for the branch amide.
PEG_DIACIDS = [
    "OCCOCCOCCC(=O)O", "OCCOCCOCCOCCC(=O)O", "OCCOCCOCCOCCOCCC(=O)O",
    "OCCOCCOCCOCCOCCOCCC(=O)O", "OCCCOCCOCCC(=O)O",
    "OCCOCCCC(=O)O", "OCCOCCOCCCC(=O)O", "OCCCOCCOCCOCCC(=O)O",
    "OCCOCCOCCOCCCC(=O)O", "OCCCOCCOCCCC(=O)O",
]
PEG_BR = [
    "COCCBr", "COCCOCCBr", "COCCOCCOCCBr", "COCCOCCOCCOCCBr",
    "COCCOCCOCCOCCOCCBr", "CCOCCOCCBr", "CCCOCCOCCBr",
    "COCCOCCOCCCBr", "CCOCCOCCOCCBr", "COCCOCCOCCOCCCBr",
]
BRANCHES = [
    "NC(CO)CO", "NC(CO)(CO)CO", "CC(N)(CO)CO", "CCC(N)(CO)CO",
    "NCC(O)CO", "NC(CO)CCO", "NC(CO)CCCO", "NC(CO)C(C)CO",
    "NC(CO)C(O)CO", "NC(CO)CC(O)CO",
]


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


KNOWN_CPT = {104842: "SN38", 60700: "topotecan"}


def load_cpt(n=10):
    d = json.load(open("/tmp/pubchem_overlap.json"))
    phenol = Chem.MolFromSmarts("[OX2H1]c")
    rows = []
    known_ids = set()
    for cid in KNOWN_CPT:
        s = d["sn38_smiles"].get(str(cid))
        if not s:
            u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES/JSON"
            s = requests.get(u, timeout=60).json()["PropertyTable"]["Properties"][0]["SMILES"]
        m = Chem.MolFromSmiles(s)
        if m and m.HasSubstructMatch(phenol):
            rows.append((str(cid), s, Descriptors.MolWt(m), MurckoScaffold.MurckoScaffoldSmiles(mol=m)))
            known_ids.add(str(cid))
    rest = []
    for cid, s in d["sn38_smiles"].items():
        if str(cid) in known_ids:
            continue
        m = Chem.MolFromSmiles(s) if s else None
        if not m or any(m.HasSubstructMatch(b) for b in BAD if b):
            continue
        if not m.HasSubstructMatch(phenol):
            continue
        mw = Descriptors.MolWt(m)
        if 300 <= mw <= 550:
            rest.append((cid, s, mw, MurckoScaffold.MurckoScaffoldSmiles(mol=m)))
    picked = pick_diverse(rest, max(0, n - len(rows)))
    return rows + picked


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
    ap.add_argument("--max-valid", type=int, default=200)
    ap.add_argument("--out", default="data/processed/focused_branched_pilot.csv")
    args = ap.parse_args()

    cpts = load_cpt(10)
    print(f"CPT payloads: {len(cpts)}", flush=True)
    phosgene = Chem.MolFromSmiles(pilot.PHOSGENE_SMILES)
    seen, rows, attempts = set(), [], 0
    t0 = time.time()
    for peg_acid_smi in PEG_DIACIDS:
        peg_acid = Chem.MolFromSmiles(peg_acid_smi)
        step1 = run(pilot.ESTER, (MSA2, peg_acid))
        if not step1:
            continue
        for s1 in step1:
            for br_smi in BRANCHES:
                br = Chem.MolFromSmiles(br_smi)
                step2 = run(pilot.AMIDE, (s1, br))
                for s2 in step2:
                    for ccid, csmi, _, _ in cpts:
                        cpt = Chem.MolFromSmiles(csmi)
                        step3 = run(pilot.CARBONATE, (cpt, phosgene, s2))
                        for s3 in step3:
                            for peg_br_smi in PEG_BR:
                                peg_br = Chem.MolFromSmiles(peg_br_smi)
                                for s4 in run(ETHER, (s3, peg_br)):
                                    attempts += 1
                                    if len(Chem.GetMolFrags(s4)) != 1:
                                        continue
                                    if not s4.HasSubstructMatch(MSA2_CORE) or not s4.HasSubstructMatch(SN38_CORE):
                                        continue
                                    mw = Descriptors.MolWt(s4)
                                    if not (700 <= mw <= 1400):
                                        continue
                                    if any(s4.HasSubstructMatch(b) for b in BAD if b):
                                        continue
                                    smi = Chem.MolToSmiles(s4, isomericSmiles=True)
                                    if smi in seen:
                                        continue
                                    seen.add(smi)
                                    rows.append({
                                        "ID": f"FBR-{len(rows):06d}",
                                        "SMILES": smi,
                                        "msa2": "MSA-2",
                                        "msa2_linkage": "ester",
                                        "peg_acid": peg_acid_smi,
                                        "branch": br_smi,
                                        "cpt_cid": ccid,
                                        "peg_cap": peg_br_smi,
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
