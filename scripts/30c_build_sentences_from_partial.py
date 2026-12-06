#!/usr/bin/env python3
"""Build literature_sentences.csv from the corpus index + any fetched XML.

This is a fallback for when the main collector is interrupted during the
full-text phase: the index CSV is already saved, and each fetched XML is
cached under data/raw/literature_xml/. This script reconstructs the sentence
table without re-running the searches.

Run:
    python scripts/30c_build_sentences_from_partial.py
"""

from __future__ import annotations

import hashlib
import importlib.util
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "collector", ROOT / "scripts/30_collect_literature_corpus.py"
)
_m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_m)
KEYWORDS = _m.KEYWORDS
extract_sections = _m.extract_sections
split_sentences = _m.split_sentences
RAW_XML = ROOT / "data/raw/literature_xml"


def main() -> None:
    index = pd.read_csv(ROOT / "data/processed/literature_corpus_index.csv")
    sentences = []
    n_xml = 0
    for _, rec in index.iterrows():
        source_id = rec["pmcid"] if isinstance(rec["pmcid"], str) and rec["pmcid"] else rec["source_id"]
        chunks = []
        if isinstance(rec["abstract"], str) and rec["abstract"]:
            chunks.append(("abstract", rec["abstract"]))
        pmcid = rec["pmcid"] if isinstance(rec["pmcid"], str) else ""
        xml_path = RAW_XML / f"{pmcid}.xml"
        if pmcid and xml_path.exists():
            n_xml += 1
            chunks.extend(extract_sections(xml_path.read_bytes()))
        for section, text in chunks:
            for sent in split_sentences(text):
                if not KEYWORDS.search(sent):
                    continue
                sentences.append({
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
                })
    df = pd.DataFrame(sentences).drop_duplicates("sentence_id")
    df.to_csv(ROOT / "data/processed/literature_sentences.csv", index=False)
    print(f"Index {len(index)}; XML used {n_xml}; sentences {len(df)}")


if __name__ == "__main__":
    main()
