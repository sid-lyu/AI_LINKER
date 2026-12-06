#!/usr/bin/env python3
"""Build a large combinatorial MSA-2–linker–SN38 library (10^5–10^6 scale).

The previous expanded library had 8,214 conjugates — small enough that brute-force
Chemprop scoring is cheap, so a recall cascade is unnecessary.  This script
increases the linker fragment set to ~100 and enumerates all two-fragment
combinations across five linker classes and six architectures.

The goal is scale, not a final synthesis list:
    - reaction SMARTS enumeration
    - single-fragment / core / MW filters
    - global deduplication
    - fast RDKit descriptors (SAscore is deferred to the shortlist stage)

Outputs:
    data/processed/large_conjugates.csv
    data/processed/large_library_summary.json

Run:
    python scripts/17_build_large_library.py --workers 8
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

MSA2_SMILES = "COC1=C(C=C2C(=C1)C=C(S2)C(=O)CCC(=O)O)OC"
SN38_SMILES = "CCC1=C2CN3C(=CC4=C(C3=O)COC(=O)[C@@]4(CC)O)C2=NC5=C1C=C(C=C5)O"
PHOSGENE_SMILES = "O=C(Cl)Cl"

MSA2 = Chem.MolFromSmiles(MSA2_SMILES)
SN38 = Chem.MolFromSmiles(SN38_SMILES)
PHOSGENE = Chem.MolFromSmiles(PHOSGENE_SMILES)

MSA2_CORE = Chem.MolFromSmarts("COc1cc2cc(C(=O)[#6])sc2cc1OC")
SN38_CORE = Chem.MolFromSmarts(
    "CCc1c2c(nc3ccc([OX2])cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C]3(O)CC"
)

REACTIONS = {
    "AMIDE": AllChem.ReactionFromSmarts(
        "[C:1](=[O:2])([O;H1:3])[#6:4].[N;H2,H1:5][#6:6]"
        ">>[C:1](=[O:2])([N:5][#6:6])[#6:4].[OH2:3]"
    ),
    "ESTER": AllChem.ReactionFromSmarts(
        "[C:1](=[O:2])([O;H1:3])[#6:4].[O;H1:5][#6:6]"
        ">>[C:1](=[O:2])([O:5][#6:6])[#6:4].[OH2:3]"
    ),
    "CARBONATE": AllChem.ReactionFromSmarts(
        "[c:1][OX2H1:2].[C:3](=[O:4])(Cl)Cl.[OX2H1:5][#6:6]"
        ">>[c:1][O:2][C:3](=[O:4])[O:5][#6:6]"
    ),
    "PHENOL_ESTER": AllChem.ReactionFromSmarts(
        "[c:1][OX2H1:2].[C:3](=[O:4])([O;H1:5])[#6:6]"
        ">>[c:1][O:2][C:3](=[O:4])[#6:6].[OH2:5]"
    ),
    "CARBAMATE": AllChem.ReactionFromSmarts(
        "[c:1][OX2H1:2].[C:3](=[O:4])(Cl)Cl.[N;H2,H1:5][#6:6]"
        ">>[c:1][O:2][C:3](=[O:4])[N:5][#6:6]"
    ),
}

ARCH_SPECS = {
    "A_amide_carbonate": ("amino_alcohol", "AMIDE", "CARBONATE", "amide", "carbonate", "carbonate"),
    "B_ester_carbonate": ("diol", "ESTER", "CARBONATE", "ester", "carbonate", "carbonate"),
    "C_amide_ester": ("amino_acid", "AMIDE", "PHENOL_ESTER", "amide", "ester", "ester"),
    "D_ester_ester": ("hydroxy_acid", "ESTER", "PHENOL_ESTER", "ester", "ester", "ester"),
    "E_amide_carbamate": ("diamine", "AMIDE", "CARBAMATE", "amide", "carbamate", "carbamate"),
    "F_ester_carbamate": ("amino_alcohol", "ESTER", "CARBAMATE", "ester", "carbamate", "carbamate"),
}


def build_fragments(max_fragments: int = 0) -> list[str]:
    """Bivalent spacer fragments.  No internal N-H / O-H / COOH to keep the
    terminal handles unambiguous.  Each fragment starts and ends with carbon
    (or a ring closure that can be extended); invalid concatenations are
    filtered later by RDKit."""
    frags: set[str] = set()

    # alkyl
    for n in range(1, 17):
        frags.add("C" * n)

    # PEG-like
    for m in range(1, 13):
        frags.add("CCO" * m + "C")
    for m in range(1, 9):
        frags.add("COC" * m)

    # tertiary amines / amides / ureas / carbamates / sulfonamides
    frags.update(
        [
            "CCN(C)CC",
            "CCN(CC)CC",
            "CCN1CCN(CC1)CC",
            "CCN1CCOCC1",
            "CCN(C)C(=O)CC",
            "CCN(CC)C(=O)CC",
            "CCS(=O)(=O)N(CC)CC",
            "CCN(C)C(=O)N(C)CC",
            "CCN(C)C(=O)OCC",
            "CCCN(C)CCC",
            "CCN(CC)CCC",
            "CCN1CCN(CC1)CCC",
            "CCN(C)CCN(C)CC",
            "CCN(CC)CCN(CC)CC",
        ]
    )

    # aromatics / heteroaromatics
    frags.update(
        [
            "Cc1ccc(cc1)C",
            "Cc1ccc(cc1)OC",
            "Cc1ccc(cc1)OCC",
            "Cc1ccc(cc1)S(=O)(=O)C",
            "Cc1ccc(cc1)C(=O)C",
            "Cc1ccc(cc1)N(C)C",
            "Cc1ccc(cc1)C(=O)N(C)C",
            "Cc1ccc(cc1)S(=O)(=O)N(C)C",
            "Cc1ccc(cc1)C(=O)OC",
            "Cc1ccc(cc1)COC",
            "Cc1ccc(cc1)COCC",
            "Cc1ccncc1",
            "Cc1ccsc1",
            "Cc1ccoc1",
            "Cc1ccc(cc1)CC",
            "COc1ccc(cc1)CC",
            "Cc1ccc(cc1)c1ccccc1",
            "Cc1ccc2ccccc2c1",
            "Cc1cnc(C)nc1",
            "Cc1ccc(cc1)C(=O)N(CC)CC",
        ]
    )

    # cycloalkyl / saturated heterocycles
    frags.update(
        [
            "C1CCC1",
            "C1CCCC1",
            "C1CCCCC1",
            "C1CCCCCC1",
            "C1CCCCCCC1",
            "C1CCOC1",
            "C1CCOCC1",
            "C1COCCO1",
            "C1CCN(C)CC1",
            "C1CN(C)CCN1C",
            "C1CCN(CC1)CC",
            "CC1COC1",
            "CC1CN(C)C1",
            "C1CC2CCC1C2",
            "C1CCC2CCCCC2C1",
        ]
    )

    # sulfone / thioether / disulfide
    frags.update(
        [
            "CCSCC",
            "CCS(=O)(=O)CC",
            "CCS(=O)CC",
            "CCSSCC",
            "CCSSCCOCC",
            "CCS(=O)(=O)CCC",
            "CCS(=O)(=O)N(C)CC",
        ]
    )

    # alkene / alkyne / branched / fluorinated
    frags.update(
        [
            "CC=CCC",
            "CC=C(C)CC",
            "CC#CCC",
            "CC#CCCC",
            "CC(C)CC",
            "CC(CC)CC",
            "CC(C)(C)CC",
            "CC(C)CCC(C)C",
            "CC(CC)CCC(CC)CC",
            "CC(F)(F)CC",
            "CC(F)(F)C(F)(F)CC",
            "CC(F)(F)CCC(F)(F)CC",
        ]
    )

    valid = sorted(f for f in frags if Chem.MolFromSmiles(f) is not None)
    if max_fragments and len(valid) > max_fragments:
        # deterministic subset for smoke tests
        step = max(1, len(valid) // max_fragments)
        valid = valid[::step][:max_fragments]
    return valid


def build_linker_set(prefix: str, suffix: str, fragments: list[str], n_fragments: int = 2) -> list[str]:
    """Concatenate n_fragments bivalent spacers between the two handles."""
    linkers = set()
    if n_fragments == 2:
        iterator = ((f1, f2) for f1 in fragments for f2 in fragments)
    elif n_fragments == 3:
        iterator = ((f1, f2, f3) for f1 in fragments for f2 in fragments for f3 in fragments)
    else:
        raise ValueError("n_fragments must be 2 or 3")

    for combo in iterator:
        smi = prefix + "".join(combo) + suffix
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


def make_record(mol, architecture, linker_smiles, msa2_linkage, sn38_linkage, trigger):
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return None
    if not mol.HasSubstructMatch(MSA2_CORE) or not mol.HasSubstructMatch(SN38_CORE):
        return None
    mw = float(Descriptors.MolWt(mol))
    if not (600.0 <= mw <= 2000.0):
        return None
    return {
        "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
        "architecture": architecture,
        "linker": linker_smiles,
        "msa2_linkage": msa2_linkage,
        "sn38_linkage": sn38_linkage,
        "trigger": trigger,
        "lactonization_risk": bool(msa2_linkage == "ester"),
    }


def process_chunk(task):
    architecture, linkers = task
    _, rxn1_name, rxn2_name, msa2_linkage, sn38_linkage, trigger = ARCH_SPECS[architecture]
    rxn1 = REACTIONS[rxn1_name]
    rxn2 = REACTIONS[rxn2_name]
    out = []
    for linker_smi in linkers:
        linker_mol = Chem.MolFromSmiles(linker_smi)
        if linker_mol is None:
            continue
        for inter in run_reaction(rxn1, (MSA2, linker_mol)):
            if rxn2_name in {"CARBONATE", "CARBAMATE"}:
                products = run_reaction(rxn2, (SN38, PHOSGENE, inter))
            else:
                products = run_reaction(rxn2, (SN38, inter))
            for prod in products:
                rec = make_record(prod, architecture, linker_smi, msa2_linkage, sn38_linkage, trigger)
                if rec is not None:
                    out.append(rec)
    return out


def fast_descriptors(smiles: str) -> dict | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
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
    }


def descriptor_chunk(smiles_list):
    out = []
    for smi in smiles_list:
        props = fast_descriptors(smi)
        if props is not None:
            props["SMILES"] = smi
            out.append(props)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--max-fragments", type=int, default=0)
    parser.add_argument("--chunk-size", type=int, default=200)
    parser.add_argument("--fragments-per-linker", type=int, choices=[2, 3], default=2)
    parser.add_argument("--output", default="data/processed/large_conjugates.csv")
    parser.add_argument("--summary", default="data/processed/large_library_summary.json")
    args = parser.parse_args()

    t0 = time.time()
    root = Path(__file__).resolve().parents[1]
    outdir = root / "data/processed"
    outdir.mkdir(parents=True, exist_ok=True)

    fragments = build_fragments(args.max_fragments)
    print(f"Fragments: {len(fragments)}", flush=True)

    linker_sets = {
        "amino_alcohol": build_linker_set("N", "O", fragments, args.fragments_per_linker),
        "diol": build_linker_set("O", "O", fragments, args.fragments_per_linker),
        "amino_acid": build_linker_set("N", "C(=O)O", fragments, args.fragments_per_linker),
        "hydroxy_acid": build_linker_set("O", "C(=O)O", fragments, args.fragments_per_linker),
        "diamine": build_linker_set("N", "N", fragments, args.fragments_per_linker),
    }
    for name, values in linker_sets.items():
        print(f"  {name}: {len(values)} unique linkers", flush=True)

    tasks = []
    for architecture, (linker_class, *_rest) in ARCH_SPECS.items():
        linkers = linker_sets[linker_class]
        for i in range(0, len(linkers), args.chunk_size):
            tasks.append((architecture, linkers[i : i + args.chunk_size]))
    print(f"Tasks: {len(tasks)} (workers={args.workers})", flush=True)

    records = []
    seen = set()
    counters = Counter()
    processed = 0

    ctx = mp.get_context("fork")
    with ctx.Pool(processes=args.workers) as pool:
        for result in pool.imap_unordered(process_chunk, tasks):
            processed += 1
            for rec in result:
                smi = rec["SMILES"]
                if smi in seen:
                    counters["duplicate"] += 1
                    continue
                seen.add(smi)
                records.append(rec)
                counters[rec["architecture"]] += 1
            if processed % 20 == 0 or processed == len(tasks):
                print(
                    f"  chunks {processed}/{len(tasks)} | unique {len(records):,} | elapsed {time.time()-t0:.0f}s",
                    flush=True,
                )

    print(f"Enumeration done: {len(records):,} unique conjugates", flush=True)

    # Fast descriptors in parallel
    print("Computing fast descriptors...", flush=True)
    smiles_list = [r["SMILES"] for r in records]
    desc_chunks = [smiles_list[i : i + 1000] for i in range(0, len(smiles_list), 1000)]
    desc_map = {}
    with ctx.Pool(processes=args.workers) as pool:
        for i, result in enumerate(pool.imap_unordered(descriptor_chunk, desc_chunks), 1):
            for row in result:
                desc_map[row["SMILES"]] = row
            if i % 20 == 0:
                print(f"  descriptors {i}/{len(desc_chunks)}", flush=True)

    rows = []
    for rec in records:
        props = desc_map.get(rec["SMILES"])
        if props is None:
            continue
        row = dict(rec)
        for key, value in props.items():
            if key != "SMILES":
                row[key] = value
        rows.append(row)

    df = pd.DataFrame(rows)
    df = df.sort_values(["architecture", "linker", "SMILES"]).reset_index(drop=True)
    df.insert(0, "ID", [f"LARGE-{i:07d}" for i in range(1, len(df) + 1)])
    df["SAscore"] = np.nan
    df["synth_score"] = 0.5

    csv_path = root / args.output
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(csv_path, index=False)

    summary = {
        "n_fragments": len(fragments),
        "n_fragments_per_linker": args.fragments_per_linker,
        "n_linkers": {k: len(v) for k, v in linker_sets.items()},
        "n_conjugates": int(len(df)),
        "architecture_counts": {k: int(v) for k, v in df["architecture"].value_counts().items()},
        "reaction_counts": dict(counters),
        "mw_range": [float(df["MW"].min()), float(df["MW"].max())] if len(df) else None,
        "clogp_range": [float(df["cLogP"].min()), float(df["cLogP"].max())] if len(df) else None,
        "tpsa_range": [float(df["TPSA"].min()), float(df["TPSA"].max())] if len(df) else None,
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    summary_path = root / args.summary
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    print("\nSummary:")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"\nWrote {csv_path}")


if __name__ == "__main__":
    main()
