#!/usr/bin/env python3
"""Collect a literature/patent corpus for conjugate-solubility evidence.

Why this exists
---------------
The first evidence table (35 rows) was curated manually. To scale to ~200 rows
we need a reproducible corpus:

1. Search Europe PMC with many targeted queries (papers + patents).
2. Keep title/abstract/DOI/PMCID/OA status for every hit.
3. Fetch open-access full text (JATS XML) for PMC articles.
4. Save keyword-bearing sentences from abstracts, full text, and table captions.

Europe PMC fullTextXML only covers the open-access subset. Subscription
articles and most patent full texts are not available there; patents are
indexed as abstracts (SRC:PAT), which is enough for abstract-level rows.

Outputs
-------
data/processed/literature_corpus_index.csv
data/processed/literature_sentences.csv
data/raw/literature_xml/*.xml
reports/literature_corpus_stats.md

Run
---
python scripts/30_collect_literature_corpus.py
"""

from __future__ import annotations

import hashlib
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW_XML = ROOT / "data/raw/literature_xml"
RAW_XML.mkdir(parents=True, exist_ok=True)

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
HEADERS = {"User-Agent": "AI_LINKER-literature-mining/1.0 (academic research)"}

# Targeted queries. `SRC:PAT` gives patent abstracts; the rest are papers.
QUERIES = [
    # MSA-2 / STING
    ('MSA-2 prodrug', '"MSA-2" AND (prodrug OR conjugate OR solubility OR linker)'),
    ('MSA-2 ester', '"MSA-2" AND (ester OR amide OR carbonate OR carbamate)'),
    ('STING agonist prodrug', '"STING agonist" AND (prodrug OR conjugate OR solubility)'),
    ('STING agonist ADC', '"STING agonist" AND ("antibody-drug conjugate" OR "antibody drug conjugate")'),
    ('STING agonist lipophilicity', '"STING agonist" AND (lipophilicity OR "aqueous solubility" OR precipitation)'),
    ('MSA-2 pharmacokinetics', '"MSA-2" AND (pharmacokinetics OR "plasma stability" OR lactone)'),
    # SN38 / camptothecin
    ('SN38 prodrug', '("SN-38" OR SN38) AND (prodrug OR conjugate OR linker)'),
    ('SN38 ADC', '("SN-38" OR SN38) AND ("antibody-drug conjugate" OR "antibody drug conjugate")'),
    ('SN38 solubility', '("SN-38" OR SN38) AND (solubility OR soluble OR insoluble)'),
    ('irinotecan prodrug', 'irinotecan AND prodrug AND (solubility OR release OR stability)'),
    ('camptothecin prodrug', 'camptothecin AND prodrug AND (solubility OR release OR stability)'),
    ('exatecan conjugate', 'exatecan AND (conjugate OR linker OR solubility)'),
    ('deruxtecan solubility', 'deruxtecan AND (solubility OR aggregation OR linker)'),
    ('sacituzumab linker', 'sacituzumab AND (linker OR stability OR solubility)'),
    ('EZN-2208', 'EZN-2208 OR "PEG-SN38" OR "PEG SN38"'),
    ('CL2A SN38', 'CL2A AND ("SN-38" OR SN38)'),
    ('glucuronide SN38', '(glucuronide OR glucuronidase) AND ("SN-38" OR SN38 OR camptothecin)'),
    ('cathepsin SN38', '"cathepsin B" AND ("SN-38" OR SN38 OR camptothecin)'),
    ('Val-Cit SN38', '("Val-Cit" OR "Val Cit" OR PABC) AND ("SN-38" OR SN38)'),
    # Linker chemistry
    ('carbonate linker', '"carbonate linker" AND (conjugate OR prodrug OR stability)'),
    ('carbamate linker', '"carbamate linker" AND (conjugate OR prodrug OR stability)'),
    ('ester prodrug solubility', '"ester prodrug" AND (solubility OR "aqueous solubility" OR hydrolysis)'),
    ('phosphate prodrug', '"phosphate prodrug" AND (solubility OR stability)'),
    ('amino acid prodrug', '"amino acid prodrug" AND (solubility OR stability OR transporter)'),
    ('PEG prodrug', '"PEG" AND prodrug AND (solubility OR half-life)'),
    ('self-immolative', '"self-immolative" AND (linker OR prodrug)'),
    ('hydrophilic linker ADC', '"hydrophilic linker" AND ("antibody-drug conjugate" OR ADC)'),
    ('PEG linker ADC', '"PEG linker" AND ("antibody-drug conjugate" OR ADC)'),
    ('peptide linker ADC', '"peptide linker" AND ("antibody-drug conjugate" OR ADC)'),
    ('ADC aggregation', '("antibody-drug conjugate" OR ADC) AND (aggregation OR "hydrophobic interaction" OR solubility)'),
    ('DAR solubility', '"drug-antibody ratio" AND (solubility OR aggregation OR hydrophobicity)'),
    ('linker payload solubility', '"linker-payload" AND (solubility OR aggregation OR hydrophobicity)'),
    ('payload aqueous solubility', 'payload AND "aqueous solubility" AND (ADC OR conjugate)'),
    ('dual drug conjugate', '"dual drug conjugate" OR "drug-drug conjugate" OR "dual payload"'),
    ('disulfide linker', '"disulfide linker" AND (conjugate OR prodrug OR stability)'),
    ('hydrazone linker', '"hydrazone linker" AND (conjugate OR prodrug OR stability)'),
    ('beta-glucuronide linker', '"β-glucuronide" OR "beta-glucuronide" AND (linker OR prodrug)'),
    ('lysosomal linker', 'lysosomal AND (linker OR cleavage) AND (conjugate OR prodrug)'),
    ('plasma stability linker', '"plasma stability" AND (linker OR conjugate OR prodrug)'),
    # Patents (abstracts indexed by Europe PMC)
    ('PAT SN38', '"SN-38" AND SRC:PAT'),
    ('PAT SN38 conjugate', '("SN-38" OR SN38) AND (conjugate OR prodrug) AND SRC:PAT'),
    ('PAT ADC linker', '("antibody-drug conjugate" OR "antibody drug conjugate") AND linker AND SRC:PAT'),
    ('PAT hydrophilic linker', '("hydrophilic linker" OR "PEG linker") AND SRC:PAT'),
    ('PAT camptothecin', 'camptothecin AND (conjugate OR prodrug) AND SRC:PAT'),
    ('PAT STING', '"STING agonist" AND SRC:PAT'),
    ('PAT MSA-2', '"MSA-2" AND SRC:PAT'),
    ('PAT dual payload', '("dual payload" OR "drug-drug conjugate") AND SRC:PAT'),
]

KEYWORDS = re.compile(
    r"(solub|insolub|mg/mL|mg ml|mM\b|µM|μM|logS|log S|precipitat|aggregat|turbid|"
    r"release|hydroly|cleav|t1/2|half-life|half life|stable|stability|unstable|"
    r"degrad|plasma|esterase|cathepsin|glucuronidase|glutathione|\bGSH\b|"
    r"pH 7\.4|pH 5\.0|aqueous|water-soluble|water soluble)",
    re.IGNORECASE,
)


def get(url: str, params: dict | None = None, timeout: int = 30, tries: int = 2):
    last = None
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
            if r.status_code == 200:
                return r
            last = f"HTTP {r.status_code}"
        except Exception as exc:  # noqa: BLE001
            last = f"{type(exc).__name__}: {exc}"
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed after {tries} tries: {url} ({last})")


def search(query: str, page_size: int = 40, result_type: str = "core") -> list[dict]:
    params = {
        "query": query,
        "format": "json",
        "pageSize": page_size,
        "resultType": result_type,
    }
    r = get(f"{EPMC}/search", params=params)
    data = r.json()
    return data.get("resultList", {}).get("result", [])


def record_key(rec: dict) -> str:
    for k in ("doi", "pmcid", "id"):
        v = rec.get(k)
        if v:
            return f"{k}:{v}".lower()
    return "title:" + hashlib.md5((rec.get("title") or "").encode()).hexdigest()


def collect_index() -> pd.DataFrame:
    rows: dict[str, dict] = {}
    for i, (label, query) in enumerate(QUERIES, 1):
        print(f"[search {i}/{len(QUERIES)}] {label}", flush=True)
        try:
            hits = search(query)
        except Exception as exc:  # noqa: BLE001
            print(f"[WARN] query failed: {label}: {exc}", flush=True)
            continue
        for rec in hits:
            key = record_key(rec)
            if key not in rows:
                rows[key] = {
                    "key": key,
                    "source_id": rec.get("id", ""),
                    "source": rec.get("source", ""),
                    "pmcid": rec.get("pmcid", ""),
                    "doi": rec.get("doi", ""),
                    "title": (rec.get("title") or "").strip(),
                    "year": rec.get("pubYear", ""),
                    "journal": rec.get("journalTitle", ""),
                    "is_open_access": rec.get("isOpenAccess", ""),
                    "abstract": (rec.get("abstractText") or "").strip(),
                    "query_hits": label,
                }
            else:
                rows[key]["query_hits"] += ";" + label
        print(f"[search] {label}: {len(hits)} hits (total unique {len(rows)})")
        time.sleep(0.4)
    df = pd.DataFrame(rows.values())
    return df


def local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def extract_sections(xml_bytes: bytes) -> list[tuple[str, str]]:
    """Return [(section, text)] from JATS XML, including abstract and captions."""
    try:
        root = ET.fromstring(xml_bytes)
    except ET.ParseError:
        return []
    out: list[tuple[str, str]] = []

    # Abstract
    for el in root.iter():
        if local_name(el.tag) == "abstract":
            text = " ".join("".join(el.itertext()).split())
            if text:
                out.append(("abstract", text))

    # Body paragraphs; track nearest section title.
    body = None
    for el in root.iter():
        if local_name(el.tag) == "body":
            body = el
            break
    if body is not None:
        for sec in body.iter():
            if local_name(sec.tag) != "sec":
                continue
            title = ""
            for child in list(sec):
                if local_name(child.tag) == "title":
                    title = " ".join("".join(child.itertext()).split())
                    break
            for p in sec.iter():
                if local_name(p.tag) == "p":
                    text = " ".join("".join(p.itertext()).split())
                    if text:
                        out.append((title or "body", text))

    # Table/figure captions often carry the key numbers.
    for el in root.iter():
        if local_name(el.tag) in {"caption", "table-wrap-foot"}:
            text = " ".join("".join(el.itertext()).split())
            if text:
                out.append(("caption", text))
    return out


def split_sentences(text: str) -> list[str]:
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return []
    # Protect common abbreviations before splitting.
    protected = re.sub(r"\b(e\.g|i\.e|vs|approx|ca|Fig|Ref|No)\.", r"\1<DOT>", text)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(])", protected)
    return [p.replace("<DOT>", ".").strip() for p in parts if p.strip()]


def fetch_fulltext(pmcid: str) -> tuple[str, str]:
    if not pmcid:
        return pmcid, ""
    url = f"{EPMC}/{pmcid}/fullTextXML"
    try:
        r = get(url, timeout=60, tries=2)
        path = RAW_XML / f"{pmcid}.xml"
        path.write_bytes(r.content)
        return pmcid, r.text
    except Exception as exc:  # noqa: BLE001
        return pmcid, f"ERROR:{exc}"


def main() -> None:
    index = collect_index()
    index.to_csv(ROOT / "data/processed/literature_corpus_index.csv", index=False)
    print(f"\nUnique records: {len(index)}")
    print(index["source"].value_counts().to_string())

    # Full text only for PMC open-access records.
    ft_records = index[
        index["pmcid"].astype(str).str.startswith("PMC")
        & index["is_open_access"].astype(str).str.upper().eq("Y")
    ].drop_duplicates("pmcid")
    print(f"OA PMC records to fetch: {len(ft_records)}")

    fulltext: dict[str, str] = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(fetch_fulltext, p): p for p in ft_records["pmcid"]}
        for i, fut in enumerate(as_completed(futures), 1):
            pmcid, text = fut.result()
            fulltext[pmcid] = text
            if i % 10 == 0:
                print(f"[fulltext] {i}/{len(futures)}")

    # Build sentence table.
    sentences: list[dict] = []
    for _, rec in index.iterrows():
        source_id = rec["pmcid"] or rec["source_id"] or rec["doi"]
        chunks: list[tuple[str, str]] = []
        if rec["abstract"]:
            chunks.append(("abstract", rec["abstract"]))
        pmcid = rec["pmcid"]
        if pmcid in fulltext and not fulltext[pmcid].startswith("ERROR:"):
            chunks.extend(extract_sections(fulltext[pmcid].encode("utf-8")))
        for section, text in chunks:
            for sent in split_sentences(text):
                if not KEYWORDS.search(sent):
                    continue
                sentences.append(
                    {
                        "source_id": source_id,
                        "source": rec["source"],
                        "pmcid": pmcid,
                        "doi": rec["doi"],
                        "title": rec["title"],
                        "year": rec["year"],
                        "section": section,
                        "sentence": sent,
                        "sentence_id": hashlib.md5(
                            f"{source_id}|{section}|{sent}".encode()
                        ).hexdigest()[:12],
                    }
                )

    sent_df = pd.DataFrame(sentences).drop_duplicates("sentence_id")
    sent_df.to_csv(ROOT / "data/processed/literature_sentences.csv", index=False)

    n_ft = sum(1 for v in fulltext.values() if not v.startswith("ERROR:"))
    lines = [
        "# Literature corpus stats",
        "",
        f"- Unique records: **{len(index)}**",
        f"- Papers: {(index['source'].isin(['MED', 'PMC', 'PPR'])).sum()}",
        f"- Patents: {(index['source'] == 'PAT').sum()}",
        f"- OA PMC full texts fetched: **{n_ft}** / {len(ft_records)} attempted",
        f"- Keyword-bearing sentences: **{len(sent_df)}**",
        "",
        "## Records by source",
        "",
        "```",
        index["source"].value_counts().to_string(),
        "```",
        "",
        "## Files",
        "",
        "- `data/processed/literature_corpus_index.csv`",
        "- `data/processed/literature_sentences.csv`",
        "- `data/raw/literature_xml/`",
    ]
    (ROOT / "reports/literature_corpus_stats.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"\nSentences: {len(sent_df)}; full texts: {n_ft}")
    print("Wrote reports/literature_corpus_stats.md")


if __name__ == "__main__":
    main()
