"""Preclinical literature search via Consensus API with PubMed fallback.

Inputs:
    --target STR          Molecular target name (e.g., "CDK4/6").
    --disease STR         Disease context (e.g., "triple-negative breast cancer").
    --max-results INT     Maximum unique papers to return (default 50).
    --years INT           Restrict to last N years (default 5).
    --output-dir DIR      Output directory.

Outputs:
    <output_dir>/preclinical_search_results.csv

Example:
    export CONSENSUS_API_KEY=...
    python preclinical_search.py --target "CDK4/6" \
        --disease "triple-negative breast cancer" \
        --max-results 50 --years 5 --output-dir out/
"""

from __future__ import annotations

import argparse
import datetime as _dt
import os
import random
import sys
import time
from pathlib import Path
from typing import Any

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas with: pip install pandas")

try:
    import requests
except ImportError:
    sys.exit("Install requests with: pip install requests")


CONSENSUS_URL = "https://api.consensus.app/v1/quick_search"
PUBMED_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
PUBMED_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def build_queries(target: str, disease: str) -> list[str]:
    """Two phrasings per (target, disease)."""
    return [
        f"{target} {disease} preclinical",
        f"{target} {disease} in vitro in vivo",
    ]


def parse_consensus_paper(item: dict[str, Any]) -> dict[str, Any] | None:
    title = item.get("title", "") or ""
    if not title:
        return None

    authors = item.get("authors", []) or []
    if isinstance(authors, list) and authors:
        names: list[str] = []
        for a in authors[:10]:
            n = a.get("name") if isinstance(a, dict) else a
            if n:
                names.append(str(n))
        authors_str = ", ".join(names) + (" et al." if len(authors) > 10 else "")
    else:
        authors_str = ""

    year = item.get("publish_year") or item.get("year") or ""
    pub_date = f"{year}-01-01" if year else ""
    journal = item.get("journal_name") or item.get("journal") or ""
    journal_display = f"{journal} ({year})" if journal and year else journal

    doi = item.get("doi", "") or ""
    consensus_url = item.get("url", "") or ""
    paper_url = (
        f"https://doi.org/{doi}" if doi else consensus_url
    )

    return {
        "source": "Consensus",
        "pmid": "",
        "doi": doi,
        "title": title,
        "authors": authors_str,
        "journal": journal_display,
        "publication_date": pub_date,
        "abstract": item.get("abstract", "") or "",
        "takeaway": item.get("takeaway", "") or "",
        "keywords": item.get("study_type", "") or "",
        "url": paper_url,
    }


def query_consensus(
    query: str,
    api_key: str,
    limit: int = 50,
    year_min: int | None = None,
    max_retries: int = 3,
) -> list[dict[str, Any]]:
    """Single Consensus API query with retry on rate limit."""
    headers = {"x-api-key": api_key, "Accept": "application/json"}
    params: dict[str, Any] = {
        "query": query.strip(),
        "limit": max(1, min(int(limit), 50)),
    }
    if year_min is not None:
        params["year_min"] = year_min

    delay = random.uniform(1, 3)
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.get(CONSENSUS_URL, headers=headers,
                             params=params, timeout=30)
        except requests.exceptions.RequestException as e:
            print(f"    request error ({e}); retrying...")
            time.sleep(delay)
            delay = min(delay * 2, 60)
            continue

        if r.status_code == 200:
            data = r.json()
            results = data.get("results") if isinstance(data, dict) else None
            if not isinstance(results, list):
                return []
            papers = [parse_consensus_paper(it) for it in results
                      if isinstance(it, dict)]
            return [p for p in papers if p is not None]
        if r.status_code == 401:
            print("    Consensus API key invalid or expired")
            return []
        if r.status_code == 429:
            print(f"    rate limited, retrying in {delay:.0f}s...")
            time.sleep(delay)
            delay = min(delay * 2, 60)
            continue
        print(f"    Consensus HTTP {r.status_code}")
        return []
    return []


def query_pubmed(
    query: str,
    limit: int = 50,
    year_min: int | None = None,
) -> list[dict[str, Any]]:
    """Fallback PubMed E-utilities search."""
    term = query
    if year_min is not None:
        term = f"{term} AND {year_min}:3000[dp]"

    try:
        r = requests.get(
            PUBMED_ESEARCH,
            params={"db": "pubmed", "term": term, "retmax": limit,
                    "retmode": "json"},
            timeout=30,
        )
        r.raise_for_status()
        ids = r.json().get("esearchresult", {}).get("idlist", [])
    except (requests.exceptions.RequestException, ValueError) as e:
        print(f"    PubMed esearch failed: {e}")
        return []

    if not ids:
        return []

    try:
        r = requests.get(
            PUBMED_EFETCH,
            params={"db": "pubmed", "id": ",".join(ids),
                    "rettype": "abstract", "retmode": "xml"},
            timeout=60,
        )
        r.raise_for_status()
    except requests.exceptions.RequestException as e:
        print(f"    PubMed efetch failed: {e}")
        return []

    # Minimal XML parsing — extract title and abstract per PMID
    import xml.etree.ElementTree as ET
    papers: list[dict[str, Any]] = []
    try:
        root = ET.fromstring(r.text)
        for article in root.findall(".//PubmedArticle"):
            pmid_el = article.find(".//PMID")
            title_el = article.find(".//ArticleTitle")
            abstract_els = article.findall(".//Abstract/AbstractText")
            year_el = article.find(".//PubDate/Year")
            journal_el = article.find(".//Journal/Title")
            papers.append({
                "source": "PubMed",
                "pmid": pmid_el.text if pmid_el is not None else "",
                "doi": "",
                "title": title_el.text if title_el is not None else "",
                "authors": "",
                "journal": journal_el.text if journal_el is not None else "",
                "publication_date":
                    f"{year_el.text}-01-01" if year_el is not None and year_el.text else "",
                "abstract": " ".join(
                    (a.text or "") for a in abstract_els
                ),
                "takeaway": "",
                "keywords": "",
                "url":
                    f"https://pubmed.ncbi.nlm.nih.gov/{pmid_el.text}/"
                    if pmid_el is not None else "",
            })
    except ET.ParseError as e:
        print(f"    PubMed XML parse failed: {e}")
        return []

    return papers


def deduplicate(papers: list[dict[str, Any]]) -> list[dict[str, Any]]:
    seen_dois: set[str] = set()
    seen_titles: set[str] = set()
    unique: list[dict[str, Any]] = []
    for p in papers:
        doi = (p.get("doi") or "").strip()
        title = (p.get("title") or "").strip().lower()
        if doi and doi in seen_dois:
            continue
        if title and title in seen_titles:
            continue
        unique.append(p)
        if doi:
            seen_dois.add(doi)
        if title:
            seen_titles.add(title)
    return unique


def search_preclinical(
    target: str,
    disease: str,
    max_results: int = 50,
    years: int = 5,
    output_dir: str | Path = "preclinical_results",
) -> list[dict[str, Any]]:
    """End-to-end search returning deduplicated papers and saving CSV."""
    print("=" * 70)
    print("PRECLINICAL LITERATURE SEARCH")
    print("=" * 70)
    print(f"  target:  {target}")
    print(f"  disease: {disease}")
    print(f"  years:   last {years}")
    print(f"  max:     {max_results}\n")

    year_min = _dt.date.today().year - years
    queries = build_queries(target, disease)

    api_key = os.environ.get("CONSENSUS_API_KEY")
    use_pubmed = api_key is None
    if use_pubmed:
        print("  CONSENSUS_API_KEY not set — using PubMed fallback")

    all_papers: list[dict[str, Any]] = []
    for i, q in enumerate(queries, 1):
        remaining = max_results - len(all_papers)
        if remaining <= 0:
            break
        limit = min(remaining, 50)
        print(f"  query {i}: \"{q}\" (limit={limit})")
        if use_pubmed:
            batch = query_pubmed(q, limit=limit, year_min=year_min)
        else:
            batch = query_consensus(q, api_key=api_key, limit=limit,
                                    year_min=year_min)
        all_papers.extend(batch)
        print(f"    -> {len(batch)} results")

    unique = deduplicate(all_papers)
    unique.sort(key=lambda x: x.get("publication_date", ""), reverse=True)
    unique = unique[:max_results]

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    csv_path = out / "preclinical_search_results.csv"
    if unique:
        df = pd.DataFrame(unique)
        cols = ["source", "pmid", "doi", "title", "authors", "journal",
                "publication_date", "keywords", "abstract", "takeaway", "url"]
        df = df[[c for c in cols if c in df.columns]]
        df.to_csv(csv_path, index=False, encoding="utf-8")

    print(f"\n✓ Literature search completed: {len(unique)} unique papers / {csv_path}")
    return unique


def main() -> None:
    parser = argparse.ArgumentParser(description="Preclinical literature search.")
    parser.add_argument("--target", required=True)
    parser.add_argument("--disease", required=True)
    parser.add_argument("--max-results", type=int, default=50)
    parser.add_argument("--years", type=int, default=5)
    parser.add_argument("--output-dir", default="preclinical_results")
    args = parser.parse_args()

    search_preclinical(
        target=args.target, disease=args.disease,
        max_results=args.max_results, years=args.years,
        output_dir=args.output_dir,
    )


if __name__ == "__main__":
    main()
