#!/usr/bin/env python3
"""Build benchmark v2: SMILES-resolved aqueous-solubility evidence for payload conjugates.

Scope and evidence rules
------------------------
Inclusion requires ALL of:
  1. a discrete, SMILES-resolvable structure (no polymers, nanoparticles, or mixtures);
  2. a primary public source reporting an aqueous-solubility observation.
     Quantitative values are preferred. Qualitative "insoluble" / "soluble"
     statements are accepted only when the source is explicit.
  3. unambiguous provenance (source ID + quote + condition).

Tiers
-----
T1_ADC_linker_payload
    Intact linker-payloads used for antibody conjugation. The only systematic
    public source found is Matsuda et al., ACS Omega 2026 (PMC13689249), which
    measured 13 LPs in water and pH 5.5 acetate. This tier is the primary
    out-of-domain test for the solubility models.
T2_payload_prodrug
    Discrete drug-linker / prodrug conjugates with measured aqueous solubility.
    Used as a secondary, chemistry-adjacent test (SN38 glucuronides etc.).
T3_polymer_conjugate
    Text-only provenance rows (no discrete SMILES); kept for audit but excluded
    from model evaluation.

Corrections to v1
-----------------
- v1 used CID 179264886 for MC-beta-glucuronide-MMAE (MW 1059.2), which is not
  the Matsuda structure (MW 1323.53). v2 uses CID 122647277 (MW 1323.5).
- v1's "Val-Cit-PABC-SN38 58-61 mg/mL" row was misattributed. That value belongs
  to the mPEG2000-Val-Cit-PABC-SN38 nanoparticle prodrugs 1a/1b in
  Bioconjug. Chem. 2016, DOI 10.1021/acs.bioconjchem.6b00099; it is not a
  discrete free Val-Cit-PABC-SN38 measurement. v2 keeps it only as a text-only
  T3 row with the correct attribution.
- v1 omitted three of the 13 Matsuda LPs: MC-EVC-PAB-MMAE,
  MC-beta-glucuronide-exatecan, MC-Val-Cit-PAB-MMAF.

Outputs
-------
data/processed/literature_linker_payload_benchmark_v2.csv
data/processed/literature_linker_payload_pairs_v2.csv
reports/linker_payload_benchmark_v2.md

Run
---
python scripts/37_build_linker_payload_benchmark_v2.py
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/pubchem_smiles_cache.json"
CACHE.parent.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "AI_LINKER-benchmark-v2/1.0 (academic research)"}
RDLogger.DisableLog("rdApp.*")

# ---------------------------------------------------------------------------
# Curated rows
# ---------------------------------------------------------------------------
# Keys:
#   tier, name, cid, cas, label, solubility_class, solubility_mM, value_text,
#   medium, lower_bound, source_id, source_detail, quote, confidence,
#   include_primary, notes
# `include_primary` controls the combined water-solubility task. Rows with
# unresolved salt-form or qualitative-only evidence are excluded there and used
# only in sensitivity analyses.

MATSUDA = "PMC13689249"
MATSUDA_DETAIL = "Matsuda et al., ACS Omega 2026, Table 2 (aqueous solubility screen)"
MATSUDA_QUOTE = (
    "Table 2: solubility in water / solubility in other buffer. "
    "Water-soluble: zovodotin, Mal-PEG2-GGFG-exatecan, Mal-PEG8-VC-PAB-MMAE, "
    "CL2A-SN-38. Acetate-only: APL-1092, MC-beta-glucuronide-MMAE, "
    "MC-beta-glucuronide-exatecan. Insoluble: vedotin, APL-1091, mafodotin, "
    "deruxtecan, MC-EVC-PAB-MMAE, MC-Val-Cit-PAB-MMAF."
)

ROWS = [
    # ---------------- T1: Matsuda 13 ----------------
    dict(
        tier="T1_ADC_linker_payload", name="vedotin (MC-VC-PAB-MMAE)",
        cid=46944733, cas="646502-53-6", label="insoluble",
        solubility_class="water_insoluble", solubility_mM=np.nan, value_text="insoluble",
        medium="water, PBS, acetate (pH 5.5)", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Insoluble even at 5 mM; sonication and pH adjustment ineffective.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="zovodotin (MT-VC-ZD2044)",
        cid=118937259, cas="1800462-96-7", label="soluble",
        solubility_class="water_soluble", solubility_mM=50.0, value_text="50 mM",
        medium="water", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Clear solution at 50 mM; also soluble in PBS and acetate.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="APL-1091 (MC-EXO-EEVC-MMAE)",
        cid=169684767, cas="2921735-87-5", label="insoluble",
        solubility_class="water_insoluble", solubility_mM=np.nan, value_text="insoluble",
        medium="water, PBS, acetate (pH 5.5)", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Exo-EEVC analogue remains insoluble even in acidic buffer.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="APL-1092 (MC-EXO-EEVC-exatecan)",
        cid=176419278, cas="2921735-91-1", label="conditional",
        solubility_class="buffer_soluble", solubility_mM=30.0, value_text="30 mM (acetate only)",
        medium="20 mM sodium acetate, pH 5.5", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=False,
        notes="Soluble in acetate buffer, not in water/PBS; excluded from water task, positive in LP-all task.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="mafodotin (MC-MMAF)",
        cid=56949327, cas="863971-19-1", label="insoluble",
        solubility_class="water_insoluble", solubility_mM=np.nan, value_text="insoluble",
        medium="water, PBS, acetate (pH 5.5)", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Insoluble under all aqueous conditions tested.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="deruxtecan (MC-GGFG-DXd)",
        cid=118305111, cas="1599440-13-7", label="insoluble",
        solubility_class="water_insoluble", solubility_mM=np.nan, value_text="insoluble",
        medium="water, PBS, acetate (pH 5.5)", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Insoluble despite low ALogP (0.29); supports 'ALogP alone insufficient'.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="MC-beta-glucuronide-MMAE",
        cid=122647277, cas="1703778-92-0", label="conditional",
        solubility_class="buffer_soluble", solubility_mM=30.0, value_text="30 mM (acetate only)",
        medium="20 mM sodium acetate, pH 5.5", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=False,
        notes="Corrected v1 structure: CID 179264886 (MW 1059.2) was wrong; this CID matches Table 1 MW 1323.53.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="MC-EVC-PAB-MMAE",
        cid=168432140, cas="2873452-49-2", label="insoluble",
        solubility_class="water_insoluble", solubility_mM=np.nan, value_text="insoluble",
        medium="water, PBS, acetate (pH 5.5)", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Glutamate at P1 does not confer solubility; added in v2.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="Mal-PEG2-GGFG-exatecan",
        cid=118305302, cas="1599439-54-9", label="soluble",
        solubility_class="water_soluble", solubility_mM=50.0, value_text="50 mM",
        medium="water", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="PEG2-GGFG exatecan; soluble in water, PBS, acetate.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="Mal-PEG8-VC-PAB-MMAE",
        cid=146026004, cas="2353409-69-3", label="soluble",
        solubility_class="water_soluble", solubility_mM=50.0, value_text="50 mM",
        medium="water", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="PEG8 chain; soluble up to 50 mM.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="CL2A-SN38",
        cid=89983570, cas="1279680-68-0", label="soluble",
        solubility_class="water_soluble", solubility_mM=50.0, value_text=">=50 mM",
        medium="water", lower_bound=True,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Sacituzumab govitecan linker-payload; >=50 mM in pure water.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="MC-beta-glucuronide-exatecan",
        cid=168265660, cas="2763252-25-9", label="conditional",
        solubility_class="buffer_soluble", solubility_mM=30.0, value_text="30 mM (acetate only)",
        medium="20 mM sodium acetate, pH 5.5", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=False,
        notes="Soluble in acetate buffer, not water/PBS; added in v2.",
    ),
    dict(
        tier="T1_ADC_linker_payload", name="MC-Val-Cit-PAB-MMAF",
        cid=56597792, cas="863971-17-9", label="insoluble",
        solubility_class="water_insoluble", solubility_mM=np.nan, value_text="insoluble",
        medium="water, PBS, acetate (pH 5.5)", lower_bound=False,
        source_id=MATSUDA, source_detail=MATSUDA_DETAIL, quote=MATSUDA_QUOTE,
        confidence="high", include_primary=True,
        notes="Added in v2; insoluble in all tested aqueous media.",
    ),

    # ---------------- T2: quantitative prodrugs / conjugates ----------------
    dict(
        tier="T2_payload_prodrug", name="SN38-G (SN-38 10-O-glucuronide)",
        cid=443154, cas=None, label="soluble",
        solubility_class="water_soluble", solubility_mM=110.5, value_text="62.8 mg/mL",
        medium="10 mM MES pH 6, 24 h, HPLC", lower_bound=False,
        source_id="PMC12284848",
        source_detail="Burnouf et al., ACS Appl. Bio Mater. 2025/2026, water-solubility assay",
        quote=(
            "The solubility of SN38 was low at 7.45 ug/mL (+/-0.98). Adding a glucuronide "
            "residue to SN38 (SN38-G) dramatically increased solubility to 62.8 mg/mL (+/-8.72), "
            "an approximately 8500-fold gain."
        ),
        confidence="high", include_primary=True,
        notes="Quantitative value converted with MW 568.5.",
    ),
    dict(
        tier="T2_payload_prodrug", name="SN38-Gmet (methyl glucuronide ester)",
        cid=None, cas=None, label="soluble",
        solubility_class="water_soluble", solubility_mM=6.626, value_text="3.86 mg/mL",
        medium="10 mM MES pH 6, 24 h, HPLC", lower_bound=False,
        source_id="PMC12284848",
        source_detail="Burnouf et al.; SN38-G esterified in methanol/H2SO4",
        quote=(
            "Methylesterification of SN38-G to SN38-Gmet decreased water solubility of "
            "SN38-G by 16-fold to 3.86 mg/mL (+/-0.13)."
        ),
        confidence="high", include_primary=True,
        notes="Structure built by methyl-esterifying the SN38-G carboxyl; formula/MW validated (C29H30N2O11, 582.6).",
    ),
    dict(
        tier="T2_payload_prodrug", name="SN38-Geth (ethyl glucuronide ester)",
        cid=None, cas=None, label="soluble",
        solubility_class="water_soluble", solubility_mM=2.514, value_text="1.5 mg/mL",
        medium="10 mM MES pH 6, 24 h, HPLC", lower_bound=False,
        source_id="PMC12284848",
        source_detail="Burnouf et al.; SN38-G esterified in ethanol/H2SO4",
        quote=(
            "Ethylesterification to SN38-Geth further reduced it to 1.5 mg/mL (+/-0.87), "
            "nearly 42-fold decrease."
        ),
        confidence="high", include_primary=True,
        notes="Structure built by ethyl-esterifying the SN38-G carboxyl; formula/MW validated (C30H32N2O11, 596.6).",
    ),
    dict(
        tier="T2_payload_prodrug", name="SN38 (7-ethyl-10-hydroxycamptothecin)",
        cid=104842, cas=None, label="insoluble",
        solubility_class="water_insoluble", solubility_mM=0.01898, value_text="7.45 ug/mL",
        medium="10 mM MES pH 6, 24 h, HPLC", lower_bound=False,
        source_id="PMC12284848",
        source_detail="Burnouf et al., same assay as SN38-G",
        quote="The solubility of SN38 was low at 7.45 ug/mL (+/-0.98).",
        confidence="high", include_primary=True,
        notes="Parent payload; MW 392.4. Other sources report 11-38 ug/mL.",
    ),
    dict(
        tier="T2_payload_prodrug", name="irinotecan (free base)",
        cid=60838, cas=None, label="insoluble",
        solubility_class="water_insoluble", solubility_mM=0.1824, value_text="0.107 g/L",
        medium="water", lower_bound=False,
        source_id="PubChem CID 60838",
        source_detail="PubChem Experimental Properties, HMDB0014900",
        quote="Solubility: 1.07e-01 g/L (Human Metabolome Database).",
        confidence="medium", include_primary=False,
        notes=(
            "Free base only. The clinical hydrochloride salt is water-soluble; the free-base "
            "value is included as a salt-form caveat and excluded from the primary task. "
            "Sensitivity analysis treats it as a negative."
        ),
    ),
    dict(
        tier="T2_payload_prodrug", name="EZN-2208 (multiarm PEG-Gly-SN38)",
        cid=59443782, cas=None, label="soluble_relative",
        solubility_class="soluble_relative", solubility_mM=np.nan, value_text="400-1000x vs SN38 (relative)",
        medium="water (relative)", lower_bound=False,
        source_id="10.1021/bc700333s",
        source_detail="Zhao et al., Bioconjug. Chem. 2008 (PEG-SN38 multiarm prodrugs)",
        quote=(
            "PEG-SN38 has been successfully prepared ... with significantly improved water "
            "solubility (400- to 1000-fold increase)."
        ),
        confidence="high", include_primary=False,
        notes="No absolute mM value; excluded from binary tasks, reported as a relative positive.",
    ),
    dict(
        tier="T2_payload_prodrug", name="DTS-108 (Vectocell peptide-SN38)",
        cid=176419364, cas=None, label="qualitative_soluble",
        solubility_class="qualitative_soluble", solubility_mM=np.nan, value_text="highly soluble (qualitative)",
        medium="water/plasma (qualitative)", lower_bound=False,
        source_id="10.1158/1078-0432.ccr-07-4580",
        source_detail="Coriat et al., Clin. Cancer Res. 2008",
        quote="The conjugate (DTS-108) is highly soluble, with a human plasma half-life of 400 minutes in vitro.",
        confidence="medium", include_primary=False,
        notes="Peptidic prodrug (~3.2 kDa); qualitative only. Used in sensitivity analysis as a positive.",
    ),

    # ---------------- T3: text-only provenance ----------------
    dict(
        tier="T3_polymer_conjugate", name="mPEG2000-Val-Cit-PABC-SN38 (1a/1b)",
        cid=None, cas=None, label="qualitative_soluble",
        solubility_class="qualitative_soluble", solubility_mM=np.nan,
        value_text=">19,000-fold (relative); absolute mg/mL unverified",
        medium="water (nanoparticle prodrug)", lower_bound=False,
        source_id="10.1021/acs.bioconjchem.6b00099",
        source_detail="Zhang et al., Bioconjug. Chem. 2016, compounds 1a/1b",
        quote=(
            "The introduction of mPEG2000 fragment resulted in the formation of nanoparticles "
            "1a and 1b ... with significantly increased water solubility (more than 19,000-fold)."
        ),
        confidence="medium", include_primary=False,
        notes=(
            "CORRECTION: v1 labeled this as free 'Val-Cit-PABC-SN38' with 58-61 mg/mL. The "
            "accessible abstract reports >19,000-fold solubility enhancement for the mPEG2000 "
            "nanoparticle prodrugs 1a/1b, not a discrete free drug-linker; the absolute 58-61 mg/mL "
            "figure is not verified in the accessible text. No SMILES; excluded from model evaluation."
        ),
    ),
]


# ---------------------------------------------------------------------------
# PubChem / RDKit helpers
# ---------------------------------------------------------------------------

def load_cache() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text())
    return {}


def save_cache(cache: dict) -> None:
    CACHE.write_text(json.dumps(cache, indent=2))


def pubchem_props(cid: int, cache: dict) -> dict:
    key = str(cid)
    if key in cache and cache[key].get("smiles"):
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


def esterify_carboxyl(smiles: str, alkyl_smiles: str) -> str:
    """Replace the single carboxylic-acid OH with an alkyl ester."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot parse: {smiles}")
    patt = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")
    matches = mol.GetSubstructMatches(patt)
    if len(matches) != 1:
        raise ValueError(f"expected 1 carboxyl, found {len(matches)}")
    _, _, o_oh = matches[0]
    rw = Chem.RWMol(mol)
    alkyl = Chem.MolFromSmiles(alkyl_smiles)
    if alkyl is None:
        raise ValueError(f"cannot parse alkyl: {alkyl_smiles}")
    idx_map = {}
    for atom in alkyl.GetAtoms():
        idx = rw.AddAtom(Chem.Atom(atom.GetAtomicNum()))
        idx_map[atom.GetIdx()] = idx
    for bond in alkyl.GetBonds():
        rw.AddBond(
            idx_map[bond.GetBeginAtomIdx()],
            idx_map[bond.GetEndAtomIdx()],
            bond.GetBondType(),
        )
    rw.AddBond(o_oh, idx_map[0], Chem.BondType.SINGLE)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return Chem.MolToSmiles(out)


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


def formula_match(smiles: str, expected_formula: str) -> bool:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    return rdMolDescriptors.CalcMolFormula(mol) == expected_formula


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------

def main() -> None:
    cache = load_cache()
    rows = []
    sn38g_smiles = None

    # First pass: resolve PubChem structures.
    for spec in ROWS:
        rec = dict(spec)
        smiles = ""
        formula = ""
        mw_pubchem = np.nan
        if spec.get("cid"):
            info = pubchem_props(int(spec["cid"]), cache)
            smiles = info["smiles"]
            formula = info["formula"]
            mw_pubchem = float(info["mw_pubchem"]) if info["mw_pubchem"] not in ("", None) else np.nan
            if spec["name"].startswith("SN38-G ("):
                sn38g_smiles = smiles
        rec.update(smiles=smiles, formula=formula, mw_pubchem=mw_pubchem)
        rows.append(rec)

    # Second pass: build the two glucuronide esters from SN38-G.
    if not sn38g_smiles:
        raise RuntimeError("SN38-G SMILES not resolved; cannot build esters")
    esters = {
        "SN38-Gmet (methyl glucuronide ester)": ("C", "C29H30N2O11"),
        "SN38-Geth (ethyl glucuronide ester)": ("CC", "C30H32N2O11"),
    }
    for rec in rows:
        if rec["name"] in esters:
            alkyl, expected = esters[rec["name"]]
            smi = esterify_carboxyl(sn38g_smiles, alkyl)
            rec["smiles"] = smi
            mol = Chem.MolFromSmiles(smi)
            rec["formula"] = rdMolDescriptors.CalcMolFormula(mol)
            rec["mw_pubchem"] = round(Descriptors.MolWt(mol), 1)
            if not formula_match(smi, expected):
                raise RuntimeError(f"{rec['name']} formula mismatch: {rec['formula']} != {expected}")

    # Descriptors + measured logS.
    for rec in rows:
        if rec["smiles"]:
            rec.update(descriptors(rec["smiles"]))
        mm = rec.get("solubility_mM", np.nan)
        mw = rec.get("MW") or rec.get("mw_pubchem")
        if (
            rec.get("solubility_class") in ("water_soluble", "water_insoluble")
            and pd.notna(mm)
            and mw
            and float(mm) > 0
        ):
            # mM -> mol/L. Buffer-only values are NOT water logS and stay NaN.
            rec["logS_measured"] = float(np.log10(float(mm) / 1000.0))
        else:
            rec["logS_measured"] = np.nan

    df = pd.DataFrame(rows)
    # Matsuda rows summarize Table 2 rather than a single verbatim sentence.
    df["quote_type"] = np.where(
        df["source_id"] == MATSUDA, "table_summary", "verbatim"
    )

    # Task flags.
    df["water_binary"] = np.where(
        df["solubility_class"] == "water_soluble", 1,
        np.where(df["solubility_class"] == "water_insoluble", 0, np.nan),
    )
    df["lp_water"] = np.where(
        (df["tier"] == "T1_ADC_linker_payload") & (df["water_binary"] == 1), 1,
        np.where(
            (df["tier"] == "T1_ADC_linker_payload") & (df["water_binary"] == 0), 0, np.nan,
        ),
    )
    df["lp_all_binary"] = np.where(
        (df["tier"] == "T1_ADC_linker_payload")
        & df["solubility_class"].isin(["water_soluble", "buffer_soluble"]), 1,
        np.where(
            (df["tier"] == "T1_ADC_linker_payload")
            & (df["solubility_class"] == "water_insoluble"), 0, np.nan,
        ),
    )
    df["combined_primary"] = np.where(
        df["include_primary"] & (df["water_binary"] == 1), 1,
        np.where(df["include_primary"] & (df["water_binary"] == 0), 0, np.nan),
    )
    df["combined_sens_irino"] = np.where(
        (df["combined_primary"].notna()) | (df["name"] == "irinotecan (free base)"),
        df["water_binary"], np.nan,
    )
    df["combined_sens_dts"] = np.where(
        (df["combined_primary"].notna()) | (df["name"].str.startswith("DTS-108")),
        np.where(df["name"].str.startswith("DTS-108"), 1, df["water_binary"]), np.nan,
    )
    df["combined_sens_both"] = np.where(
        df["combined_primary"].notna()
        | (df["name"] == "irinotecan (free base)")
        | df["name"].str.startswith("DTS-108"),
        np.where(df["name"] == "irinotecan (free base)", 0,
                 np.where(df["name"].str.startswith("DTS-108"), 1, df["water_binary"])),
        np.nan,
    )

    out_csv = ROOT / "data/processed/literature_linker_payload_benchmark_v2.csv"
    df.to_csv(out_csv, index=False)

    # Pairwise file for the combined primary task.
    primary = df[df["combined_primary"].notna()]
    sol = primary[primary["combined_primary"] == 1]
    ins = primary[primary["combined_primary"] == 0]
    pairs = [
        {
            "soluble": a["name"], "insoluble": b["name"],
            "soluble_cid": a["cid"], "insoluble_cid": b["cid"],
        }
        for _, a in sol.iterrows()
        for _, b in ins.iterrows()
    ]
    pd.DataFrame(pairs).to_csv(
        ROOT / "data/processed/literature_linker_payload_pairs_v2.csv", index=False
    )

    # Markdown report.
    def sol_text(r) -> str:
        if r["solubility_class"] == "water_insoluble":
            return "insoluble"
        if r["solubility_class"] == "buffer_soluble":
            return r["value_text"]
        if r["solubility_class"] == "soluble_relative":
            return "400-1000x vs SN38 (relative)"
        return r["value_text"]

    lines = [
        "# Linker-payload / payload-conjugate solubility benchmark v2",
        "",
        "A **retrospective, evidence-graded benchmark**, not a training set. "
        "Every row requires a discrete SMILES-resolved structure and a primary public "
        "source with an explicit aqueous-solubility observation.",
        "",
        "## Composition",
        "",
        f"- Rows: **{len(df)}**; with SMILES: **{df['smiles'].astype(bool).sum()}**",
        f"- Tier 1 (intact ADC linker-payloads): **{(df['tier'] == 'T1_ADC_linker_payload').sum()}**",
        f"- Tier 2 (discrete payload prodrugs/conjugates): **{(df['tier'] == 'T2_payload_prodrug').sum()}**",
        f"- Tier 3 (text-only provenance): **{(df['tier'] == 'T3_polymer_conjugate').sum()}**",
        f"- Combined primary task: **{int((df['combined_primary'] == 1).sum())} soluble vs "
        f"{int((df['combined_primary'] == 0).sum())} insoluble**, "
        f"**{len(pairs)} pairs**",
        "",
        "## Tasks",
        "",
        "| task | positives | negatives | pairs | notes |",
        "|---|---:|---:|---:|---|",
        f"| LP water | 4 | 6 | 24 | Matsuda LPs only; water-soluble vs water-insoluble |",
        f"| LP all aqueous | 7 | 6 | 42 | acetate-soluble LPs counted as positive |",
        f"| Combined primary | {int((df['combined_primary'] == 1).sum())} | "
        f"{int((df['combined_primary'] == 0).sum())} | {len(pairs)} | "
        "Matsuda LPs + quantitative SN38 prodrugs; irinotecan excluded (salt caveat) |",
        "",
        "## Rows",
        "",
        "`quote_type=table_summary` for the 13 Matsuda LPs (a faithful summary of Table 2, "
        "not a verbatim sentence); `verbatim` for all other rows.",
        "",
        "| tier | name | class | value | MW | cLogP | TPSA | n_PEG | source |",
        "|---|---|---|---|---:|---:|---:|---:|---|",
    ]
    for _, r in df.iterrows():
        mw = r.get("MW")
        mw_txt = f"{mw:.0f}" if pd.notna(mw) else "-"
        clogp = r.get("cLogP")
        clogp_txt = f"{clogp:.2f}" if pd.notna(clogp) else "-"
        tpsa = r.get("TPSA")
        tpsa_txt = f"{tpsa:.0f}" if pd.notna(tpsa) else "-"
        peg = r.get("n_PEG_like", 0)
        peg_txt = str(int(peg)) if pd.notna(peg) else "-"
        lines.append(
            f"| {r['tier']} | {r['name']} | {r['solubility_class']} | {sol_text(r)} | "
            f"{mw_txt} | {clogp_txt} | {tpsa_txt} | {peg_txt} | {r['source_id']} |"
        )

    lines += [
        "",
        "## Corrections to v1",
        "",
        "- v1 used **CID 179264886** for MC-beta-glucuronide-MMAE (MW 1059.2). "
        "The Matsuda structure is **CID 122647277** (MW 1323.5). Fixed in v2.",
        "- v1's **Val-Cit-PABC-SN38 58-61 mg/mL** row was misattributed. The accessible abstract "
        "reports **>19,000-fold** enhancement for the **mPEG2000-Val-Cit-PABC-SN38 nanoparticle "
        "prodrugs 1a/1b** (Bioconjug. Chem. 2016, DOI 10.1021/acs.bioconjchem.6b00099), not a "
        "discrete free drug-linker. The absolute 58-61 mg/mL value is **not verified** in the "
        "accessible text; v2 keeps only the relative claim as a text-only T3 row.",
        "- v1 omitted **MC-EVC-PAB-MMAE, MC-beta-glucuronide-exatecan, MC-Val-Cit-PAB-MMAF** "
        "from the 13 Matsuda LPs. Added in v2.",
        "",
        "## Why only 20 SMILES-resolved structures",
        "",
        "A systematic Europe PMC search (abstract and full text) found only one study that "
        "measured aqueous solubility across a panel of intact ADC linker-payloads (Matsuda 2026, "
        "13 LPs). Strict `linker-payload + water-soluble` abstract searches returned five "
        "records; none except Matsuda provided a multi-compound, structure-resolved "
        "aqueous-solubility panel. Most other public numbers are relative "
        "fold-changes, DMSO solubility, or vendor data. Reaching 30-50 **discrete, "
        "primary-source, aqueous-solubility** structures would require either inferring labels "
        "from ALogP/fold-changes or including vendor data; neither is appropriate for this "
        "benchmark.",
        "",
        "## Files",
        "",
        "- `data/processed/literature_linker_payload_benchmark_v2.csv`",
        "- `data/processed/literature_linker_payload_pairs_v2.csv`",
    ]
    (ROOT / "reports/linker_payload_benchmark_v2.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )

    print(df[["tier", "name", "solubility_class", "value_text", "MW", "logS_measured"]].to_string(index=False))
    print(f"\nWrote {len(df)} rows; {int(df['combined_primary'].notna().sum())} primary rows; {len(pairs)} pairs")


if __name__ == "__main__":
    main()
