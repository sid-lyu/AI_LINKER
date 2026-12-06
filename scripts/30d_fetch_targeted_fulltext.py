#!/usr/bin/env python3
"""Fetch open-access full text for the most relevant PMC records only.

The corpus search found 1,151 records; fetching all 730 OA PMC XMLs is slow
and mostly irrelevant. This script scores titles and fetches the top N.

Run:
    python scripts/30d_fetch_targeted_fulltext.py --top 80
"""

from __future__ import annotations

import argparse
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW_XML = ROOT / "data/raw/literature_xml"
RAW_XML.mkdir(parents=True, exist_ok=True)
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
HEADERS = {"User-Agent": "AI_LINKER-fulltext/1.0 (academic research)"}

SCORE_PATTERNS = [
    (r"MSA-2|STING agonist", 5),
    (r"SN-?38|irinotecan|camptothecin|exatecan|deruxtecan", 5),
    (r"linker", 3),
    (r"conjugat|antibody.?drug|\bADC\b", 3),
    (r"prodrug", 3),
    (r"solubility|insoluble|aqueous", 2),
    (r"glucuronide|cathepsin|lysosomal|plasma stability", 2),
    (r"carbonate|carbamate|ester|PEG|payload", 1),
]


def title_score(title: str) -> int:
    if not isinstance(title, str):
        return 0
    return sum(w for pat, w in SCORE_PATTERNS if re.search(pat, title, re.I))


def fetch(pmcid: str) -> tuple[str, str]:
    path = RAW_XML / f"{pmcid}.xml"
    if path.exists() and path.stat().st_size > 1000:
        return pmcid, "cached"
    try:
        r = requests.get(f"{EPMC}/{pmcid}/fullTextXML", headers=HEADERS, timeout=30)
        if r.status_code == 200 and len(r.content) > 1000:
            path.write_bytes(r.content)
            return pmcid, "ok"
        return pmcid, f"HTTP {r.status_code}"
    except Exception as exc:  # noqa: BLE001
        return pmcid, f"{type(exc).__name__}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=80)
    args = ap.parse_args()

    index = pd.read_csv(ROOT / "data/processed/literature_corpus_index.csv")
    oa = index[
        index["pmcid"].astype(str).str.startswith("PMC")
        & index["is_open_access"].astype(str).str.upper().eq("Y")
    ].drop_duplicates("pmcid").copy()
    oa["score"] = oa["title"].map(title_score)
    oa = oa.sort_values("score", ascending=False).head(args.top)
    print(f"Fetching {len(oa)} OA PMC full texts (top by title score)")

    ok = 0
    with ThreadPoolExecutor(max_workers=6) as pool:
        futures = {pool.submit(fetch, p): p for p in oa["pmcid"]}
        for i, fut in enumerate(as_completed(futures), 1):
            pmcid, status = fut.result()
            ok += status in {"ok", "cached"}
            if i % 10 == 0:
                print(f"[{i}/{len(futures)}] ok {ok}")
    print(f"Done: {ok}/{len(oa)} available")


if __name__ == "__main__":
    main()
