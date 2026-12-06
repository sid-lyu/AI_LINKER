#!/usr/bin/env python3
"""Smoke test for the AI_LINKER environment.

Run:
    python scripts/env_check.py
"""

import importlib
import sys


def check(mod: str) -> bool:
    try:
        m = importlib.import_module(mod)
        version = getattr(m, "__version__", "ok")
        print(f"[OK]      {mod}: {version}")
        return True
    except Exception as exc:
        print(f"[MISSING] {mod}: {type(exc).__name__}: {exc}")
        return False


def main() -> None:
    print("Python:", sys.version)
    print("-" * 60)

    modules = [
        "rdkit",
        "numpy",
        "pandas",
        "sklearn",
        "matplotlib",
        "seaborn",
        "torch",
        "chemprop",
        "pymoo",
        "optuna",
        "shap",
    ]
    results = {m: check(m) for m in modules}

    print("-" * 60)
    try:
        import torch

        print("CUDA available:", torch.cuda.is_available())
        if torch.cuda.is_available():
            print("GPU:", torch.cuda.get_device_name(0))
            print("CUDA runtime:", torch.version.cuda)
    except Exception as exc:
        print("torch check failed:", exc)

    print("-" * 60)
    try:
        from rdkit import Chem
        from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

        smiles = "COC1=C(OC)C=C2C=C(SC2=C1)C(=O)CCC(O)=O"
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None, "RDKit failed to parse MSA-2 SMILES"
        print("MSA-2 canonical:", Chem.MolToSmiles(mol))
        print("MW:", round(Descriptors.MolWt(mol), 2))
        print("cLogP:", round(Crippen.MolLogP(mol), 2))
        print("TPSA:", round(rdMolDescriptors.CalcTPSA(mol), 2))
    except Exception as exc:
        print("RDKit smoke test failed:", exc)

    print("-" * 60)
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem

        acid = Chem.MolFromSmiles("COC1=C(OC)C=C2C=C(SC2=C1)C(=O)CCC(O)=O")
        ethanol = Chem.MolFromSmiles("CCO")
        rxn = AllChem.ReactionFromSmarts(
            "[C:1](=[O:2])([O;H1:3])[#6:4].[O;H1:5][#6:6]"
            ">>[C:1](=[O:2])([O:5][#6:6])[#6:4].[OH2:3]"
        )
        products = rxn.RunReactants((acid, ethanol))
        assert products, "Esterification produced no products"
        product = products[0][0]
        Chem.SanitizeMol(product)
        product_smiles = Chem.MolToSmiles(product)
        print("Esterification product:", product_smiles)
        assert "CCOC(=O)CCC(=O)" in product_smiles, "Unexpected esterification product"
        print("Reaction smoke test: OK")
    except Exception as exc:
        print("Reaction smoke test failed:", exc)

    print("-" * 60)
    core_ok = all(results[m] for m in ["rdkit", "numpy", "pandas", "sklearn", "torch", "chemprop"])
    print("Core imports OK:", core_ok)


if __name__ == "__main__":
    main()
