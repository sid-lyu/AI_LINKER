#!/usr/bin/env python3
"""Build the 200-row literature/patent evidence table (v2).

Strategy
--------
- Tier A: the 35 manually curated rows from v1 (high confidence).
- Tier B: auto-extracted rows with a numeric value, a known warhead/linker,
  and a clear endpoint (solubility/release/stability/aggregation).
- Tier C: auto-extracted qualitative rows, including negative findings.

Every auto row keeps the source sentence (`evidence_quote`) so it can be
audited. Auto rows are NOT promoted to high confidence without manual review.

Negative samples
----------------
The table explicitly records unfavorable outcomes: insoluble, poorly soluble,
aggregation, precipitation, unstable, no release. These are the hard negatives
the model currently lacks.

Outputs
-------
data/processed/literature_evidence_table_v2.csv
data/processed/literature_negative_samples.csv
reports/literature_evidence_v2_report.md

Run
---
python scripts/33_build_evidence_v2.py
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
HEADERS = {"User-Agent": "AI_LINKER-evidence/2.0 (academic research)"}

COLUMNS = [
    "row_id", "tier", "source_id", "source_type", "year", "title", "doi", "pmcid",
    "molecule", "warhead_a", "warhead_b", "linker", "attachment", "assay",
    "condition", "endpoint", "value", "unit", "logS", "release", "stability",
    "polarity", "evidence_quote", "confidence", "extraction_method", "use_for",
]

# Canonical names -> (warhead_a, warhead_b)
KNOWN_MOLECULES = {
    "MSA-2": ("MSA-2", ""),
    "SN-38": ("SN-38", ""),
    "SN38": ("SN-38", ""),
    "irinotecan": ("SN-38", ""),
    "exatecan": ("exatecan", ""),
    "deruxtecan": ("exatecan", ""),
    "DXd": ("exatecan", ""),
    "MMAE": ("MMAE", ""),
    "MMAF": ("MMAF", ""),
    "CL2A": ("SN-38", ""),
    "CL2A-SN38": ("SN-38", ""),
    "CL2A-SN-38": ("SN-38", ""),
    "MC-VC-PAB-MMAE": ("MMAE", ""),
    "MC-GGFG-DXd": ("exatecan", ""),
    "EZN-2208": ("SN-38", ""),
    "zovodotin": ("MMAE", ""),
    "vedotin": ("MMAE", ""),
    "mafodotin": ("MMAF", ""),
    "APL-1091": ("MMAE", ""),
    "APL-1092": ("exatecan", ""),
    "sacituzumab": ("SN-38", ""),
    "trastuzumab": ("exatecan", ""),
    "T-DXd": ("exatecan", ""),
    "BMSA": ("MSA-2", "BMS-1"),
    "LP1003": ("camptothecin", ""),
    "LP3004": ("camptothecin", ""),
    "BMS-1": ("BMS-1", ""),
}

LINKER_TERMS = [
    "PEG", "polyethylene glycol", "carbonate", "carbamate", "ester", "amide",
    "glucuronide", "Val-Cit", "Val Cit", "PABC", "disulfide", "hydrazone",
    "peptide", "sulfonamide", "phosphate", "phosphonamidate", "self-immolative",
    "ether", "Pt(IV)", "maleimide", "click", "β-elimination", "beta-elimination",
    "CL2A", "MC-VC-PAB", "GGFG", "VC-PAB", "EEVC", "PSar", "polysarcosine",
]

RELEVANT_TITLE = re.compile(
    r"(MSA-2|STING|SN-?38|camptothecin|irinotecan|exatecan|deruxtecan|"
    r"linker|conjugat|prodrug|antibody.?drug|\bADC\b|solubility|glucuronide|"
    r"cathepsin|carbonate|carbamate|PEG|payload|topoisomerase)",
    re.IGNORECASE,
)

NEGATIVE_RE = re.compile(
    r"(insolub|poorly solub|low solub|limited solub|not solub|precipitat|"
    r"aggregat|turbid|unstable|degrad|failed|no release|not released|"
    r"too stable|hydrolytically stable|poor stability)",
    re.IGNORECASE,
)
POSITIVE_RE = re.compile(
    r"(highly solub|water-soluble|water soluble|improved solub|enhanced solub|"
    r"increase.{0,20}solub|soluble at|soluble in|stable|released|release of|"
    r"cleaved|hydrolyzed|hydrolysed|≥|up to)",
    re.IGNORECASE,
)


def get_json(url: str, params: dict, timeout: int = 60, tries: int = 3):
    last = None
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
            if r.status_code == 200:
                return r.json()
            last = f"HTTP {r.status_code}"
        except Exception as exc:  # noqa: BLE001
            last = f"{type(exc).__name__}: {exc}"
        import time
        time.sleep(1.0 * (attempt + 1))
    print(f"[WARN] {last}: {url}")
    return {}


def extra_negative_abstracts() -> list[dict]:
    """A small second pass focused on negative/unfavorable results."""
    queries = [
        'insoluble AND (conjugate OR prodrug OR linker)',
        '"poorly soluble" AND (conjugate OR prodrug OR payload)',
        'aggregation AND ("antibody-drug conjugate" OR ADC)',
        '"low solubility" AND (drug OR prodrug OR conjugate)',
        'precipitation AND (conjugate OR prodrug OR linker)',
        'unstable AND linker AND (conjugate OR prodrug)',
        '"no release" AND linker AND conjugate',
        'insoluble AND SRC:PAT',
        '"poor solubility" AND SRC:PAT',
        '"MSA-2" AND (insoluble OR precipitation OR aggregation OR "poor solubility")',
        '("SN-38" OR SN38) AND (insoluble OR precipitation OR aggregation OR "poor solubility")',
        '"STING agonist" AND (insoluble OR precipitation OR aggregation OR "poor solubility")',
    ]
    out = []
    for q in queries:
        data = get_json(
            f"{EPMC}/search",
            {"query": q, "format": "json", "pageSize": 25, "resultType": "core"},
        )
        for rec in data.get("resultList", {}).get("result", []):
            abstract = (rec.get("abstractText") or "").strip()
            if not abstract:
                continue
            out.append({
                "source_id": rec.get("pmcid") or rec.get("id") or rec.get("doi", ""),
                "source": rec.get("source", ""),
                "pmcid": rec.get("pmcid", ""),
                "doi": rec.get("doi", ""),
                "title": (rec.get("title") or "").strip(),
                "year": rec.get("pubYear", ""),
                "section": "abstract_negative_pass",
                "sentence": abstract,
            })
    return out


def split_sentences(text: str) -> list[str]:
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return []
    protected = re.sub(r"\b(e\.g|i\.e|vs|approx|ca|Fig|Ref|No)\.", r"\1<DOT>", text)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(])", protected)
    return [p.replace("<DOT>", ".").strip() for p in parts if p.strip()]


def detect_molecule(text: str) -> tuple[str, str, str]:
    hits = []
    for name, (a, b) in KNOWN_MOLECULES.items():
        m = re.search(rf"(?<![A-Za-z0-9]){re.escape(name)}(?![A-Za-z0-9])", text, re.I)
        if m:
            hits.append((name, a, b, m.start(), m.end()))
    if not hits:
        return "", "", ""
    # Prefer the longest match and drop shorter overlapping matches
    # (e.g. CL2A-SN38 should not also yield CL2A and SN-38).
    hits.sort(key=lambda x: (x[4] - x[3]), reverse=True)
    kept = []
    for h in hits:
        if any(h[3] < k[4] and h[4] > k[3] for k in kept):
            continue
        kept.append(h)
    names = "; ".join(dict.fromkeys(h[0] for h in kept))
    warheads = "; ".join(dict.fromkeys(h[1] for h in kept if h[1]))
    return names, warheads, ""


def detect_linker(text: str) -> str:
    found = []
    low = text.lower()
    for term in LINKER_TERMS:
        if term.lower() in low:
            found.append(term)
    return "; ".join(dict.fromkeys(found))


def detect_condition(text: str) -> str:
    parts = []
    m = re.search(r"pH\s*(\d+(?:\.\d+)?)", text, re.I)
    if m:
        parts.append(f"pH {m.group(1)}")
    m = re.search(r"(\d+)\s*°C", text)
    if m:
        parts.append(f"{m.group(1)} °C")
    for medium in ["PBS", "plasma", "serum", "water", "buffer", "acetate", "RPMI", "DMEM", "medium"]:
        if re.search(rf"\b{medium}\b", text, re.I):
            parts.append(medium)
            break
    for enzyme in ["esterase", "PLE", "cathepsin", "glucuronidase", "GSH", "glutathione", "ascorbate"]:
        if re.search(rf"\b{enzyme}\b", text, re.I):
            parts.append(enzyme)
            break
    return ", ".join(parts)


def detect_endpoint(text: str) -> str:
    low = text.lower()
    if re.search(r"insolub|poorly solub|low solub|precipitat|aggregat|turbid", low):
        return "solubility/aggregation"
    if re.search(r"solub|mg/ml|mm\b|µm|μm|logs|log s", low):
        return "solubility"
    if re.search(r"release|hydroly|cleav", low):
        return "release"
    if re.search(r"stable|stability|degrad|half-life|t1/2|plasma", low):
        return "stability"
    return "other"


def extract_value(text: str, endpoint: str) -> tuple[str, str]:
    # logS
    m = re.search(r"log\s*S\s*[=:≈~]?\s*(-?\d+(?:\.\d+)?)", text, re.I)
    if m:
        return m.group(1), "logS"
    # fold improvement
    m = re.search(r"(\d+(?:\.\d+)?)\s*(?:-|–|to)\s*(\d+(?:\.\d+)?)\s*[- ]?fold", text, re.I)
    if m:
        return f"{m.group(1)}–{m.group(2)}", "fold"
    m = re.search(r"(\d+(?:\.\d+)?)\s*[- ]?fold", text, re.I)
    if m:
        return m.group(1), "fold"
    # concentration range / single value
    m = re.search(
        r"(\d+(?:\.\d+)?)\s*(?:-|–|to)\s*(\d+(?:\.\d+)?)\s*(mg/mL|mg ml|mM|µM|μM|nM)\b",
        text, re.I,
    )
    if m:
        return f"{m.group(1)}–{m.group(2)}", m.group(3)
    m = re.search(r"(≥|>=|up to|~|≈)?\s*(\d+(?:\.\d+)?)\s*(mg/mL|mg ml|mM|µM|μM|nM)\b", text, re.I)
    if m:
        prefix = m.group(1) or ""
        return f"{prefix}{m.group(2)}", m.group(3)
    # percent
    m = re.search(r"(\d+(?:\.\d+)?)\s*%", text)
    if m:
        return m.group(1), "%"
    # time
    m = re.search(r"(?:t1/2|half-life|half life|stable for|released within|within)\s*(?:of|was|~|≈|:|about)?\s*(\d+(?:\.\d+)?)\s*(h|hours|min|minutes|d|days)\b", text, re.I)
    if m:
        return m.group(1), m.group(2)
    return "", ""


def polarity(text: str, endpoint: str) -> str:
    strong_neg = re.search(
        r"insolub|poorly solub|low solub|limited solub|not solub|precipitat|"
        r"aggregat|turbid",
        text, re.I,
    )
    if strong_neg:
        return "negative"
    if endpoint == "solubility" and re.search(r"(mM|mg/mL|mg ml|µM|μM)", text, re.I):
        return "positive"
    neg = NEGATIVE_RE.search(text)
    pos = POSITIVE_RE.search(text)
    if neg and pos:
        # "stable in PBS but hydrolyzed in plasma" is nuanced.
        return "mixed" if re.search(r"\bbut\b|\bhowever\b", text, re.I) else "negative"
    if neg:
        return "negative"
    if pos:
        return "positive"
    return "neutral"


def score_row(row: dict) -> float:
    s = 0.0
    if row["value"]:
        s += 2
    if row["molecule"]:
        s += 2
    if row["linker"]:
        s += 1.5
    if row["condition"]:
        s += 1
    if row["endpoint"] in {"solubility", "solubility/aggregation"}:
        s += 2
    if row["polarity"] == "negative":
        s += 2
    if 40 <= len(row["evidence_quote"]) <= 350:
        s += 1
    if row["section"] not in {"abstract", "abstract_negative_pass"}:
        s += 1
    return s


def make_row(sent: dict) -> dict:
    text = sent["sentence"]
    endpoint = detect_endpoint(text)
    value, unit = extract_value(text, endpoint)
    mol_name, warhead_a, warhead_b = detect_molecule(text)
    if not mol_name:
        # Fall back to the title only when the sentence names no molecule.
        mol_name, warhead_a, warhead_b = detect_molecule(str(sent.get("title", "")))
    return {
        "tier": "",
        "source_id": sent.get("source_id", ""),
        "source_type": "patent" if sent.get("source") == "PAT" else "paper",
        "section": sent.get("section", ""),
        "year": sent.get("year", ""),
        "title": sent.get("title", ""),
        "doi": sent.get("doi", ""),
        "pmcid": sent.get("pmcid", ""),
        "molecule": mol_name,
        "warhead_a": warhead_a,
        "warhead_b": warhead_b,
        "linker": detect_linker(text),
        "attachment": "",
        "assay": endpoint,
        "condition": detect_condition(text),
        "endpoint": endpoint,
        "value": value,
        "unit": unit,
        "logS": value if unit == "logS" else "",
        "release": "yes" if re.search(r"releas|hydroly|cleav", text, re.I) else "",
        "stability": "yes" if re.search(r"stable|stability", text, re.I) else "",
        "polarity": polarity(text, endpoint),
        "evidence_quote": text,
        "confidence": "medium" if value and mol_name else "low",
        "extraction_method": "auto_sentence_v2",
    }


def main() -> None:
    # Tier A: manually curated v1.
    v1 = pd.read_csv(ROOT / "data/processed/literature_evidence_table.csv")
    v1_rows = []
    for _, r in v1.iterrows():
        d = {c: "" for c in COLUMNS}
        d.update({k: r.get(k, "") for k in v1.columns})
        d["tier"] = "A"
        d["evidence_quote"] = ""
        d["extraction_method"] = "manual_v1"
        d["polarity"] = (
            "negative" if str(r.get("assay", "")).lower().startswith("solubility")
            and "insoluble" in str(r.get("value", "")).lower()
            else "positive" if r.get("assay") else "neutral"
        )
        v1_rows.append(d)
    print(f"Tier A: {len(v1_rows)}")

    # Auto sentences from the corpus.
    sent_path = ROOT / "data/processed/literature_sentences.csv"
    if not sent_path.exists():
        raise FileNotFoundError("Run scripts/30_collect_literature_corpus.py first")
    sent = pd.read_csv(sent_path)
    print(f"Corpus sentences: {len(sent)}")

    # Add a focused negative pass (optional; can be slow).
    import os
    extra = [] if os.environ.get("SKIP_EXTRA") == "1" else extra_negative_abstracts()
    if extra:
        extra_sent = []
        for rec in extra:
            for s in split_sentences(rec["sentence"]):
                if re.search(r"insolub|poorly solub|low solub|precipitat|aggregat|unstable|degrad|no release", s, re.I):
                    extra_sent.append({**rec, "sentence": s})
        if extra_sent:
            extra_df = pd.DataFrame(extra_sent)
            sent = pd.concat([sent, extra_df], ignore_index=True)
            print(f"Added {len(extra_sent)} negative-pass sentences")

    rows = []
    seen_quotes = set()
    for _, s in sent.iterrows():
        text = str(s["sentence"])
        title = str(s.get("title", ""))
        if not RELEVANT_TITLE.search(title):
            continue
        if len(text) < 30 or len(text) > 600:
            continue
        qhash = hashlib.md5(text.lower().encode()).hexdigest()
        if qhash in seen_quotes:
            continue
        seen_quotes.add(qhash)
        row = make_row(s)
        row["score"] = score_row(row)
        rows.append(row)
    auto = pd.DataFrame(rows).sort_values("score", ascending=False)
    print(f"Auto candidates: {len(auto)}")

    # Patent rows: keep an explicit slice so the table is not paper-only.
    patent_auto = auto[auto["source_type"] == "patent"].head(25).copy()
    patent_auto["tier"] = "P"
    non_patent = auto.drop(patent_auto.index)

    # Tier B: numeric + molecule, top 100.
    b_mask = (
        (non_patent["value"] != "")
        & (non_patent["molecule"] != "")
        & (non_patent["endpoint"] != "other")
    )
    tier_b = non_patent[b_mask].head(100).copy()
    tier_b["tier"] = "B"

    # Tier C: remaining, prefer negative/mixed polarity, then score.
    remaining = non_patent.drop(tier_b.index)
    neg = remaining[remaining["polarity"].isin(["negative", "mixed"])].head(40)
    rest = remaining.drop(neg.index).head(25)
    tier_c = pd.concat([neg, rest]).head(65 - len(patent_auto)).copy()
    tier_c["tier"] = "C"

    out = pd.concat([pd.DataFrame(v1_rows), tier_b, patent_auto, tier_c], ignore_index=True)
    if len(out) < 200:
        used = set(out["evidence_quote"].astype(str))
        fill = auto[~auto["evidence_quote"].astype(str).isin(used)].head(200 - len(out)).copy()
        fill["tier"] = "C"
        out = pd.concat([out, fill], ignore_index=True)
    out = out.head(200).copy()
    out = out.drop(columns=["row_id"], errors="ignore")
    out.insert(0, "row_id", [f"LIT-{i:04d}" for i in range(1, len(out) + 1)])

    # Precision flags: only `quantitative` rows should be used for numbers.
    q = out["evidence_quote"].fillna("").astype(str)
    interference = q.str.contains(
        r"IC50|EC50|GI50|CC50|particle size|PDI|zeta|nm\b|viability|inhibition",
        case=False, regex=True,
    )
    has_value = out["value"].notna() & (out["value"].astype(str).str.len() > 0)
    strict_sol = (
        (out["endpoint"] == "solubility")
        & has_value
        & out["unit"].astype(str).str.contains(r"mM|mg/mL|µM|μM|logS", regex=True)
        & q.str.contains(r"solub|soluble", case=False, regex=True)
        & ~interference
    )
    strict_rel = (
        (out["endpoint"] == "release")
        & has_value
        & (out["unit"].astype(str) == "%")
        & q.str.contains(r"releas", case=False, regex=True)
        & ~interference
    )
    strict_stab = (
        (out["endpoint"] == "stability")
        & has_value
        & q.str.contains(r"stable|stability|plasma|half-life", case=False, regex=True)
        & ~interference
    )
    out["use_for"] = "context"
    out.loc[strict_sol | strict_rel | strict_stab, "use_for"] = "numeric_candidate"
    out.loc[out["tier"] == "A", "use_for"] = "rule"
    out.loc[(out["use_for"] == "context") & out["polarity"].isin(["negative", "mixed"]), "use_for"] = "negative_context"

    out = out[COLUMNS]
    out.to_csv(ROOT / "data/processed/literature_evidence_table_v2.csv", index=False)
    out[out["use_for"] == "numeric_candidate"].to_csv(
        ROOT / "data/processed/literature_numeric_candidates.csv", index=False
    )

    neg_df = out[out["polarity"].isin(["negative", "mixed"])].copy()
    neg_df.to_csv(ROOT / "data/processed/literature_negative_samples.csv", index=False)

    # Stats
    stats = {
        "rows": len(out),
        "tier_A": int((out["tier"] == "A").sum()),
        "tier_B": int((out["tier"] == "B").sum()),
        "tier_C": int((out["tier"] == "C").sum()),
        "tier_P": int((out["tier"] == "P").sum()),
        "negative": int((out["polarity"] == "negative").sum()),
        "mixed": int((out["polarity"] == "mixed").sum()),
        "positive": int((out["polarity"] == "positive").sum()),
        "neutral": int((out["polarity"] == "neutral").sum()),
        "with_value": int((out["value"].notna() & (out["value"].astype(str).str.len() > 0)).sum()),
        "with_molecule": int((out["molecule"].notna() & (out["molecule"].astype(str).str.len() > 0)).sum()),
        "patents": int((out["source_type"] == "patent").sum()),
        "unique_sources": out["source_id"].nunique(),
        "numeric_candidates": int((out["use_for"] == "numeric_candidate").sum()),
        "negative_context": int((out["use_for"] == "negative_context").sum()),
        "context": int((out["use_for"] == "context").sum()),
    }
    lines = [
        "# Literature/patent evidence v2 (200 rows)",
        "",
        "## Composition",
        "",
        "| tier | rows | meaning |",
        "|---|---:|---|",
        f"| A | {stats['tier_A']} | manually curated v1 (high confidence) |",
        f"| B | {stats['tier_B']} | auto-extracted, numeric value + known molecule |",
        f"| C | {stats['tier_C']} | auto-extracted qualitative / negative findings |",
        f"| P | {stats['tier_P']} | patent abstracts (qualitative / context) |",
        "",
        f"- Unique sources: **{stats['unique_sources']}**",
        f"- Patents: **{stats['patents']}**",
        f"- Rows with a numeric value: **{stats['with_value']}**",
        f"- Rows with a known molecule: **{stats['with_molecule']}**",
        f"- Polarity: positive {stats['positive']}, negative {stats['negative']}, mixed {stats['mixed']}, neutral {stats['neutral']}",
        f"- `use_for`: rule {stats['tier_A']}, numeric_candidate {stats['numeric_candidates']}, "
        f"negative_context {stats['negative_context']}, context {stats['context']}",
        "",
        "## How to use",
        "",
        "- **Tier A** is the curated evidence for rules and candidate selection.",
        "- **Tier B** is for hypothesis generation and retrospective checks; audit the quote before citing.",
        "- **Tier C** is mainly negative/qualitative evidence; use it to avoid over-optimistic rules.",
        "- **Tier P** is patent abstract context; patent full text is not available.",
        "- Only `use_for=numeric_candidate` (7 rows) is a candidate for numbers; audit the quote first.",
        "- No row is a substitute for a conjugate-specific experiment.",
        "",
        "## Important caveat",
        "",
        "Auto-extracted values are sentence-level. A number may refer to a different compound, "
        "a different assay, or a formulation rather than the free conjugate. Always check "
        "`evidence_quote` and the source before using a row quantitatively.",
        "",
        "## Files",
        "",
        "- `data/processed/literature_evidence_table_v2.csv`",
        "- `data/processed/literature_numeric_candidates.csv`",
        "- `data/processed/literature_negative_samples.csv`",
    ]
    (ROOT / "reports/literature_evidence_v2_report.md").write_text("\n".join(lines), encoding="utf-8")
    print(stats)
    print("Wrote data/processed/literature_evidence_table_v2.csv")


if __name__ == "__main__":
    main()
