#!/usr/bin/env python3
"""Build a structured literature/patent evidence table for conjugate screening.

Sources were extracted from open-access full texts via Europe PMC and from
abstracts/patent snippets where full text was not accessible.

Important:
    - This is an EVIDENCE table, not a training set.
    - Many rows are qualitative or from different assays/conditions.
    - There is NO public whole-conjugate MSA-2–SN38 solubility dataset.

Outputs:
    data/processed/literature_evidence_table.csv
    results/metrics/literature_rule_summary.csv
    reports/literature_evidence_report.md

Run:
    python scripts/29_build_literature_evidence.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

COLUMNS = [
    "source_id", "year", "source_type", "molecule", "warhead_a", "warhead_b",
    "linker", "attachment", "assay", "condition", "endpoint", "value", "unit",
    "logS", "release", "stability", "notes", "confidence",
]


def row(**kw):
    out = {c: "" for c in COLUMNS}
    out.update(kw)
    return out


ROWS = [
    # ---------------- MSA-2 prodrugs: SAProsomes (Nat Commun 2023) ----------------
    row(source_id="PMC10390568", year=2023, source_type="paper",
        molecule="SAProsome prodrug 1", warhead_a="MSA-2", warhead_b="none",
        linker="ester (alkanol promoiety 1)", attachment="MSA-2 COOH",
        assay="PLE hydrolysis", condition="PLE 50 U/mL, PBS, 37 °C",
        endpoint="pseudo-first-order k", value="31.9", unit="10^-3 min^-1",
        release="~90% within 30 min with PLE", stability="resistant in PBS without PLE",
        notes="linker-length dependent", confidence="high"),
    row(source_id="PMC10390568", year=2023, source_type="paper",
        molecule="SAProsome prodrug 2", warhead_a="MSA-2", warhead_b="none",
        linker="ester (alkanol promoiety 2)", attachment="MSA-2 COOH",
        assay="PLE hydrolysis", condition="PLE 50 U/mL, PBS, 37 °C",
        endpoint="pseudo-first-order k", value="23.9", unit="10^-3 min^-1",
        release="~90% within 30 min with PLE", stability="resistant in PBS without PLE",
        notes="", confidence="high"),
    row(source_id="PMC10390568", year=2023, source_type="paper",
        molecule="SAProsome prodrug 3", warhead_a="MSA-2", warhead_b="none",
        linker="ester (alkanol promoiety 3)", attachment="MSA-2 COOH",
        assay="PLE hydrolysis", condition="PLE 50 U/mL, PBS, 37 °C",
        endpoint="pseudo-first-order k", value="64.1", unit="10^-3 min^-1",
        release="~90% within 30 min with PLE", stability="resistant in PBS without PLE",
        notes="", confidence="high"),
    row(source_id="PMC10390568", year=2023, source_type="paper",
        molecule="SAProsome prodrug 4", warhead_a="MSA-2", warhead_b="none",
        linker="ester (alkanol promoiety 4)", attachment="MSA-2 COOH",
        assay="PLE hydrolysis", condition="PLE 50 U/mL, PBS, 37 °C",
        endpoint="pseudo-first-order k", value="199.1", unit="10^-3 min^-1",
        release="~90% within 30 min with PLE", stability="resistant in PBS without PLE",
        notes="fastest of the series", confidence="high"),
    row(source_id="PMC10390568", year=2023, source_type="paper",
        molecule="SAProsome-1/2/4 (in vivo)", warhead_a="MSA-2", warhead_b="none",
        linker="ester", attachment="MSA-2 COOH",
        assay="efficacy", condition="MC38/4T1/B16F10, IV, 35 mg/kg MSA-2 equiv",
        endpoint="median survival", value="93–99", unit="days",
        release="", stability="", notes="vs 15 days free MSA-2; efficacy, not solubility",
        confidence="high"),

    # ---------------- MSA-2 Pt(IV) conjugates (JACS Au 2026) ----------------
    row(source_id="PMC13417285", year=2026, source_type="paper",
        molecule="Pt(IV)-MSA-2-OncoFAP conjugate 9", warhead_a="MSA-2", warhead_b="OncoFAP",
        linker="Pt(IV) axial ester", attachment="MSA-2 COOH",
        assay="stability", condition="PBS pH 7.4 and RPMI 1640, 37 °C, 50 µM",
        endpoint="intact conjugate", value="≥24", unit="h",
        release="complete within ~6 h under 10 mM ascorbate", stability="≥24 h in PBS/medium",
        notes="reductive trigger", confidence="high"),
    row(source_id="PMC13417285", year=2026, source_type="paper",
        molecule="Pt(IV)-MSA-2-OncoFAP conjugate 21b", warhead_a="MSA-2", warhead_b="OncoFAP",
        linker="Pt(IV) axial ester", attachment="MSA-2 COOH",
        assay="plasma stability", condition="mouse/human plasma, 37 °C",
        endpoint="T1/2", value="136 / 866", unit="min (mouse/human)",
        release="", stability="", notes="acceptable plasma stability", confidence="high"),
    row(source_id="PMC13417285", year=2026, source_type="paper",
        molecule="Pt(IV)-MSA-2-OncoFAP conjugate 21b", warhead_a="MSA-2", warhead_b="OncoFAP",
        linker="Pt(IV) axial ester", attachment="MSA-2 COOH",
        assay="PK (mouse)", condition="in vivo",
        endpoint="T1/2 / Cmax / AUC", value="8.92 h / 54.8 ng/mL / 383 h·ng/mL", unit="PK",
        release="", stability="", notes="", confidence="high"),

    # ---------------- MSA-2 γ-butyrolactone (ChemMedChem 2024) ----------------
    row(source_id="10.1002/cmdc.202400416", year=2024, source_type="paper",
        molecule="γ-butyrolactone MSA-2 prodrugs", warhead_a="MSA-2", warhead_b="none",
        linker="γ-substituted γ-butyrolactone", attachment="MSA-2 COOH",
        assay="solubility/hydrolysis", condition="aqueous buffer, pH 7.4/4.5",
        endpoint="qualitative", value="water-soluble", unit="",
        release="hydrolyzes back to MSA-2 via butenolide", stability="alcohol-substitution dependent",
        notes="no exact numbers in available text", confidence="medium"),

    # ---------------- MSA-2 alkanolamine ester patent (CN119219600) ----------------
    row(source_id="CN119219600A", year=2024, source_type="patent",
        molecule="MSA-2 alkanolamine ester prodrugs", warhead_a="MSA-2", warhead_b="none",
        linker="ester (Boc-protected alkanolamine, n=2–6, pref. 4)", attachment="MSA-2 COOH",
        assay="solubility/release", condition="aqueous, esterase",
        endpoint="qualitative", value="highly water-soluble", unit="",
        release="esterase-responsive", stability="", notes="patent examples; full text not accessible",
        confidence="low"),

    # ---------------- SN38 PEG conjugates ----------------
    row(source_id="EZN-2208", year=2008, source_type="paper",
        molecule="EZN-2208 (PEG-Gly-SN38)", warhead_a="none/4-arm PEG", warhead_b="SN38",
        linker="glycine ester, 20-OH", attachment="SN38 20-OH",
        assay="solubility", condition="water",
        endpoint="fold solubility improvement", value="400–1000", unit="fold",
        release="t1/2 18–22 h (mice)", stability="", notes="clinical candidate", confidence="medium"),
    row(source_id="BioconjugChem-2008-multiarm-PEG-SN38", year=2008, source_type="paper",
        molecule="multiarm PEG-SN38", warhead_a="PEG", warhead_b="SN38",
        linker="PEG-Gly, 20-OH", attachment="SN38 20-OH",
        assay="solubility", condition="water",
        endpoint="qualitative", value="improved", unit="",
        release="", stability="", notes="PEG-Gly-(20)-SN38 lead", confidence="medium"),

    # ---------------- SN38 slow-release patent (US10016411) ----------------
    row(source_id="US10016411B2", year=2018, source_type="patent",
        molecule="SN38 10-OH N-CH2-O carbamate", warhead_a="PEG", warhead_b="SN38",
        linker="β-elimination carbamate", attachment="SN38 10-OH",
        assay="release", condition="pH 7.4",
        endpoint="release t1/2", value="100–1000 (preferred 400–500)", unit="h",
        release="tunable by substituents", stability="", notes="β-elimination; patent snippet",
        confidence="medium"),

    # ---------------- SN38 cathepsin B nanoparticle ----------------
    row(source_id="10.1021/acs.bioconjchem.6b00099", year=2016, source_type="paper",
        molecule="Val-Cit-PABC-SN38 nanoparticle", warhead_a="mPEG", warhead_b="SN38",
        linker="cathepsin B Val-Cit-PABC self-immolative", attachment="SN38",
        assay="solubility", condition="aqueous",
        endpoint="solubility", value="58–61", unit="mg/mL",
        release="CTB-triggered", stability="stable >48 h",
        notes=">19,000-fold solubility enhancement", confidence="medium"),

    # ---------------- Sacituzumab govitecan CL2A ----------------
    row(source_id="10.1158/1078-0432.CCR-15-0882", year=2015, source_type="paper",
        molecule="sacituzumab govitecan (CL2A-SN38)", warhead_a="anti-TROP-2", warhead_b="SN38",
        linker="CL2A pH-sensitive carbonate", attachment="SN38 10-OH",
        assay="serum stability", condition="serum, 37 °C, 24 h",
        endpoint="drug retained", value="~79", unit="%",
        release="pH-sensitive", stability="~79% at 24 h", notes="DAR ~8; approved ADC",
        confidence="medium"),

    # ---------------- β-glucuronide SN38 ----------------
    row(source_id="Molecules-2023-MAC-glucuronide", year=2023, source_type="paper",
        molecule="MAC glucuronide phenol-linked SN38", warhead_a="albumin/MAC", warhead_b="SN38",
        linker="β-glucuronide-PABC", attachment="SN38",
        assay="plasma stability", condition="mouse/human plasma, 37 °C, 7 d",
        endpoint="intact drug-linker", value="~80", unit="%",
        release="β-glucuronidase-triggered", stability="~80% at 7 d; extrapolated t1/2 ~81 d",
        notes="high plasma stability", confidence="medium"),

    # ---------------- Matsuda et al. ACS Omega 2026: 13 linker-payloads ----------------
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="vedotin (MC-VC-PAB-MMAE)", warhead_a="none", warhead_b="MMAE",
        linker="MC-VC-PAB", attachment="payload",
        assay="aqueous solubility", condition="water, PBS, acetate; 5–50 mM; 0.2 µm filtration",
        endpoint="solubility", value="insoluble", unit="",
        logS="", release="", stability="", notes="ALogP 4.79", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="zovodotin (MT-VC-ZD2044)", warhead_a="none", warhead_b="ZD2044",
        linker="MT-VC", attachment="payload",
        assay="aqueous solubility", condition="water, PBS, acetate",
        endpoint="solubility", value="50", unit="mM",
        logS="", release="", stability="", notes="ALogP 1.38", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="APL-1091 (MC-EXO-EEVC-MMAE)", warhead_a="none", warhead_b="MMAE",
        linker="MC-EXO-EEVC", attachment="payload",
        assay="aqueous solubility", condition="water, PBS, acetate",
        endpoint="solubility", value="insoluble", unit="",
        logS="", release="", stability="", notes="ALogP 2.22", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="APL-1092 (MC-EXO-EEVC-exatecan)", warhead_a="none", warhead_b="exatecan",
        linker="MC-EXO-EEVC", attachment="payload",
        assay="aqueous solubility", condition="water, PBS, 20 mM acetate pH 5.5",
        endpoint="solubility", value="30 (acetate only)", unit="mM",
        logS="", release="", stability="", notes="ALogP 1.10; not soluble in water", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="mafodotin (MC-MMAF)", warhead_a="none", warhead_b="MMAF",
        linker="MC", attachment="payload",
        assay="aqueous solubility", condition="water, PBS, acetate",
        endpoint="solubility", value="insoluble", unit="",
        logS="", release="", stability="", notes="ALogP 4.31", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="deruxtecan (DXd)", warhead_a="none", warhead_b="DXd",
        linker="MC-GGFG", attachment="payload",
        assay="aqueous solubility", condition="water, PBS, acetate",
        endpoint="solubility", value="insoluble", unit="",
        logS="", release="", stability="", notes="ALogP 0.29; ALogP alone insufficient", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="Mal-PEG2-Gly-Gly-Phe-Gly-exatecan", warhead_a="none", warhead_b="exatecan",
        linker="Mal-PEG2-GGFG", attachment="payload",
        assay="aqueous solubility", condition="water",
        endpoint="solubility", value="50", unit="mM",
        logS="", release="", stability="", notes="PEG-containing", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="Mal-PEG8-Val-Cit-PAB-MMAE", warhead_a="none", warhead_b="MMAE",
        linker="Mal-PEG8-VC-PAB", attachment="payload",
        assay="aqueous solubility", condition="water",
        endpoint="solubility", value="up to 50", unit="mM",
        logS="", release="", stability="", notes="PEG-containing", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="CL2A-SN-38 (MC-PEG-SN-38)", warhead_a="none", warhead_b="SN38",
        linker="CL2A (PEG + pH-sensitive carbonate)", attachment="SN38 10-OH",
        assay="aqueous solubility", condition="pure water",
        endpoint="solubility", value="≥50", unit="mM",
        logS="", release="", stability="", notes="sacituzumab govitecan linker-payload; fully aqueous conjugation", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="MC-β-glucuronide-MMAE", warhead_a="none", warhead_b="MMAE",
        linker="β-glucuronide", attachment="payload",
        assay="aqueous solubility", condition="water/PBS vs 20 mM acetate pH 5.5",
        endpoint="solubility", value="insoluble in water/PBS; soluble in acetate", unit="",
        logS="", release="", stability="", notes="pH-dependent", confidence="high"),
    row(source_id="PMC13689249", year=2026, source_type="paper",
        molecule="MC-β-glucuronide-exatecan", warhead_a="none", warhead_b="exatecan",
        linker="β-glucuronide", attachment="payload",
        assay="aqueous solubility", condition="water/PBS vs 20 mM acetate pH 5.5",
        endpoint="solubility", value="insoluble in water/PBS; soluble in acetate", unit="",
        logS="", release="", stability="", notes="pH-dependent", confidence="high"),

    # ---------------- Dual-drug / heterodimer ----------------
    row(source_id="taxane-SN38-heterodimer", year="", source_type="paper/snippet",
        molecule="DTX-SN38 / CTX-SN38 heterodimer", warhead_a="taxane", warhead_b="SN38",
        linker="succinic acid diester", attachment="both drugs",
        assay="nanoassembly miscibility", condition="DSPE-PEG2000",
        endpoint="qualitative", value="improved miscibility", unit="",
        release="", stability="", notes="no numeric solubility; π-π stacking", confidence="low"),
    row(source_id="10.1021/bc800429q", year=2008, source_type="paper",
        molecule="Kratz dual-acting prodrug (DOX + paclitaxel)", warhead_a="DOX", warhead_b="paclitaxel",
        linker="maleimide-PABC-Phe-Lys", attachment="both drugs",
        assay="solubility rationale", condition="aqueous",
        endpoint="qualitative", value="lysine improves water solubility", unit="",
        release="cathepsin B", stability="", notes="albumin-binding", confidence="medium"),
    row(source_id="10.2147/IJN.S103110", year=2016, source_type="paper",
        molecule="mPEG-SN38 vs mPEG-PLA-SN38", warhead_a="mPEG", warhead_b="SN38",
        linker="ester", attachment="SN38",
        assay="release", condition="PBS pH 7.4 dialysis",
        endpoint="qualitative", value="mPEG-SN38 faster release", unit="",
        release="", stability="", notes="no half-life numbers in available text", confidence="low"),

    # ---------------- Additional 2026 open-access sources ----------------
    row(source_id="PMC13471291", year=2026, source_type="paper",
        molecule="BMSA (MSA-2–SS–BMS-1 heterobifunctional prodrug)", warhead_a="MSA-2", warhead_b="BMS-1 (PD-L1)",
        linker="disulfide (GSH-cleavable) + esterase-labile MSA-2", attachment="MSA-2 COOH",
        assay="release", condition="extracellular GSH; intracellular esterase",
        endpoint="qualitative", value="dual-trigger release", unit="",
        release="BMS-1 extracellular (GSH); MSA-2 intracellular (esterase)", stability="",
        notes="no numeric solubility/half-life in available text", confidence="medium"),
    row(source_id="PMC11990160", year=2025, source_type="paper",
        molecule="LP1003 (ether-linked camptothecin ADC)", warhead_a="antibody", warhead_b="camptothecin derivative 095",
        linker="ether bond", attachment="payload",
        assay="cathepsin B release", condition="cathepsin B, 37 °C, 9 h",
        endpoint="payload released", value="97.77", unit="%",
        release="cathepsin B-triggered", stability="ether linker improves stability",
        notes="PSar-modified LP3004 more soluble/stable than PEG control", confidence="high"),
    row(source_id="PMC11990160", year=2025, source_type="paper",
        molecule="LP3004 (PSar-modified camptothecin ADC)", warhead_a="antibody", warhead_b="camptothecin derivative",
        linker="PSar + cleavable peptide", attachment="payload",
        assay="solubility/stability", condition="aqueous",
        endpoint="qualitative", value="PSar > PEG", unit="",
        release="cathepsin B", stability="higher than PEG control",
        notes="polysarcosine hydrophilic alternative to PEG", confidence="medium"),
    row(source_id="PMC12820277", year=2026, source_type="paper",
        molecule="phosphonamidate-1-SN38 ADC", warhead_a="antibody", warhead_b="SN38",
        linker="phosphoramidate self-immolative", attachment="SN38 10-OH",
        assay="conjugation/release", condition="pH 8.3 conjugation; intracellular triggers",
        endpoint="DAR", value="8", unit="DAR",
        release="traceless release via 5-membered cyclization", stability="",
        notes="ethynyl phosphonamidate; vinyl analog failed (DAR ≤0.5)", confidence="high"),
    row(source_id="PMC13517058", year=2026, source_type="paper",
        molecule="Mc-ZD2-SN38 / SSC-ZD2-SN38 (albumin-binding PDC)", warhead_a="albumin-binding peptide", warhead_b="SN38",
        linker="β-glucuronide + self-immolative benzyl ether", attachment="SN38",
        assay="plasma half-life", condition="human/mouse plasma",
        endpoint="half-life extension", value="~100× (covalent) / ~15× (noncovalent)", unit="fold",
        release="β-glucuronidase-triggered", stability="plasma stability at 1 mM",
        notes="vs non-albumin-binding ZD2-SN38", confidence="high"),
]


def main() -> None:
    df = pd.DataFrame(ROWS, columns=COLUMNS)
    out = ROOT / "data/processed/literature_evidence_table.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)

    # Rule summary
    rules = pd.DataFrame(
        [
            {"rule": "PEG/hydrophilic linker improves aqueous solubility", "evidence": "EZN-2208 400–1000x; CL2A-SN-38 ≥50 mM; zovodotin 50 mM; Mal-PEG8 50 mM", "confidence": "high"},
            {"rule": "ALogP alone is insufficient", "evidence": "deruxtecan ALogP 0.29 but insoluble; CL2A-SN-38 highly soluble", "confidence": "high"},
            {"rule": "Ester linkers hydrolyze fast", "evidence": "SAProsomes k 24–199 ×10^-3 min^-1; ~90% in 30 min with esterase", "confidence": "high"},
            {"rule": "Carbonate/carbamate more stable than ester", "evidence": "US10016411 10-OH carbamate t1/2 100–1000 h; CL2A ~79% at 24 h", "confidence": "medium"},
            {"rule": "β-glucuronide linkers are plasma-stable", "evidence": "MAC glucuronide SN38 ~80% intact at 7 d; t1/2 ~81 d", "confidence": "medium"},
            {"rule": "MSA-2 ester prodrugs are feasible but context-dependent", "evidence": "γ-butyrolactone and alkanolamine esters water-soluble; esterase-triggered", "confidence": "medium"},
            {"rule": "No public whole-conjugate MSA-2–SN38 solubility data", "evidence": "searched Europe PMC/patents; only analog/linker-payload data", "confidence": "high"},
        ]
    )
    rules.to_csv(ROOT / "results/metrics/literature_rule_summary.csv", index=False)

    # Report
    def md_table(frame: pd.DataFrame, cols: list[str]) -> str:
        header = "| " + " | ".join(cols) + " |"
        sep = "|" + "|".join(["---"] * len(cols)) + "|"
        rows = ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in frame.iterrows()]
        return "\n".join([header, sep] + rows)

    lines = [
        "# Literature/patent evidence table",
        "",
        "## What this is",
        "",
        "A structured table of published conjugate/prodrug/linker-payload data relevant to",
        "MSA-2–SN38 screening. It is an **evidence/prior table**, not a training set.",
        "",
        f"- Rows: **{len(df)}**",
        f"- Sources: {df['source_id'].nunique()}",
        "- Hard numbers (full text): SAProsomes, Pt(IV)-MSA-2, Matsuda ACS Omega.",
        "- Abstract/patent snippets: EZN-2208, US10016411, cathepsin B SN38, sacituzumab, MAC glucuronide.",
        "- Qualitative: γ-butyrolactone, CN119219600, taxane-SN38, Kratz, mPEG-SN38.",
        "",
        "## Key rules",
        "",
        md_table(rules, ["rule", "evidence", "confidence"]),
        "",
        "## What is missing",
        "",
        "- **No public whole-conjugate MSA-2–SN38 solubility/release dataset.**",
        "- Most public data are linker–payload or single-warhead prodrugs, not the full dual conjugate.",
        "- Assay conditions differ (pH, medium, temperature, esterase/plasma).",
        "- Patent full texts were partly inaccessible (Google Patents blocked); patent rows are low/medium confidence.",
        "",
        "## How to use it for initial screening",
        "",
        "1. **Rule-based prior**: PEG/charged/hydrophilic linkers → solubility bonus; ester → faster release; carbonate/carbamate → slower; β-glucuronide → high plasma stability.",
        "2. **Architecture ranking**: A (amide+carbonate) is the safest; B (ester+carbonate) releases faster but has MSA-2 lactonization risk; E (carbamate) is too stable.",
        "3. **Do not train a deep model on these rows**: too few and too heterogeneous. Use as feature/prior/calibration.",
        "4. **Literature evidence supports EXP-00615/PILOT-0026**: PEG/piperazine hydrophilic motifs; carbonate release.",
        "",
        "## Candidate mapping",
        "",
        "| Candidate | Architecture | Literature prior | Main risk |",
        "|---|---|---|---|",
        "| PILOT-0026 | A, PEG6 + carbonate | PEG improves solubility; carbonate stability supported | RotBonds 27; MW 976 |",
        "| EXP-00615 | A, piperazine-PEG + carbonate | hydrophilic ring + PEG; carbonate supported | MW 1,014; permeability |",
        "| MINI-0011 | A, piperazine + tertiary amide | compact hydrophilic motif | amide may be too stable |",
        "| BEAM-000134 | A, 3 piperazines + sulfonamide | strong hydrophilic motif | MW 1,213; complex synthesis |",
        "| B candidates | B, ester + carbonate | ester fast release | **MSA-2 ester lactonization** |",
        "| E candidates | E, amide + carbamate | carbamate stable | **release too slow** |",
        "",
        "**Bottom line for initial screening:** the literature prior supports the **A + PEG/piperazine + carbonate** space (PILOT-0026, EXP-00615, MINI-0011). B/E are less supported as first-line chemistry. No public data exists for the exact MSA-2–SN38 whole conjugate.",
        "",
        "## Files",
        "",
        "- `data/processed/literature_evidence_table.csv`",
        "- `results/metrics/literature_rule_summary.csv`",
    ]
    (ROOT / "reports/literature_evidence_report.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"Rows: {len(df)}; sources: {df['source_id'].nunique()}")
    print(rules.to_string(index=False))
    print("Wrote reports/literature_evidence_report.md")


if __name__ == "__main__":
    main()
