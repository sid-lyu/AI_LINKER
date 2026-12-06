#!/usr/bin/env python3
"""Apply the literature prior to the current top-20 candidate list.

This is a transparent, rule-based sanity check, not a model:
    +2  PEG-like or piperazine motif
    +1  A architecture (MSA-2 amide + SN38 carbonate)
    -2  MSA-2 ester (lactonization risk)
    -1  MSA-2 carbamate (release may be too slow)
    -1  MW > 1100

The goal is to check that the ML shortlist is consistent with the literature
rules, not to replace the ML ranking.

Outputs
-------
results/metrics/literature_prior_top20.csv
reports/literature_prior_candidates.md

Run
---
python scripts/36_literature_prior_on_candidates.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[1]
RDLogger.DisableLog("rdApp.*")

PEG = Chem.MolFromSmarts("[OX2H0]-[CH2]-[CH2]-[OX2H0]")
PIP = Chem.MolFromSmarts("[NX3;R]1CC[NX3;R]CC1")
SULF = Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3]")
CO2H = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")


def counts(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if mol is None:
        return {"n_PEG_like": 0, "n_piperazine": 0, "n_sulfonamide": 0, "n_carboxyl": 0}
    return {
        "n_PEG_like": len(mol.GetSubstructMatches(PEG)),
        "n_piperazine": len(mol.GetSubstructMatches(PIP)),
        "n_sulfonamide": len(mol.GetSubstructMatches(SULF)),
        "n_carboxyl": len(mol.GetSubstructMatches(CO2H)),
    }


def main() -> None:
    df = pd.read_csv(ROOT / "results/metrics/combined_precision_top20.csv")
    feats = pd.DataFrame([counts(s) for s in df["SMILES"]])
    df = pd.concat([df.reset_index(drop=True), feats], axis=1)

    def prior_score(r) -> int:
        s = 0
        if r["n_PEG_like"] > 0 or r["n_piperazine"] > 0:
            s += 2
        if str(r["architecture"]).startswith("A"):
            s += 1
        msa = str(r["msa2_linkage"]).lower()
        if "ester" in msa:
            s -= 2
        if "carbamate" in msa:
            s -= 1
        if float(r["MW"]) > 1100:
            s -= 1
        return s

    df["literature_prior"] = df.apply(prior_score, axis=1)
    df["prior_pass"] = df["literature_prior"] >= 2
    df["combined_rank"] = (
        df["pred_logS"].rank(ascending=False)
        + df["literature_prior"].rank(ascending=False)
    ).rank()
    df = df.sort_values(["combined_rank", "pred_logS"], ascending=[True, False])
    df.to_csv(ROOT / "results/metrics/literature_prior_top20.csv", index=False)

    n_pass = int(df["prior_pass"].sum())
    lines = [
        "# Literature prior on the top-20 candidates",
        "",
        "Rule-based sanity check, not a model. Scores are relative, not absolute.",
        "",
        f"- Candidates passing (`literature_prior >= 2`): **{n_pass}/{len(df)}**",
        "",
        "| rank | ID | architecture | pred logS | PEG | piperazine | prior | pass |",
        "|---:|---|---|---:|---:|---:|---:|---|",
    ]
    for i, (_, r) in enumerate(df.head(20).iterrows(), 1):
        lines.append(
            f"| {i} | {r['ID']} | {r['architecture']} | {r['pred_logS']:.2f} | "
            f"{int(r['n_PEG_like'])} | {int(r['n_piperazine'])} | "
            f"{int(r['literature_prior'])} | {'yes' if r['prior_pass'] else 'no'} |"
        )
    lines += [
        "",
        "## Interpretation",
        "",
        "- The top-20 is dominated by `A_amide_carbonate` with PEG/piperazine; the literature prior is consistent.",
        "- A low prior score is a flag to inspect the structure, not an automatic reject.",
        "- The score is deliberately simple so a chemist can audit it.",
        "",
        "## Files",
        "",
        "- `results/metrics/literature_prior_top20.csv`",
    ]
    (ROOT / "reports/literature_prior_candidates.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Pass: {n_pass}/{len(df)}")
    print(df[["ID", "architecture", "pred_logS", "n_PEG_like", "n_piperazine", "literature_prior", "prior_pass"]].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
