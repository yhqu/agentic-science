"""EnrichR REST API client with rate-limit handling.

EnrichR runs ORA (hypergeometric / Fisher's exact) on hundreds of curated gene set
libraries. This script wraps the REST API for one or more libraries with retries.

Inputs:
    --input PATH        Plain text file with one gene symbol per line (the target list).
    --libraries L1,L2   Comma-separated EnrichR libraries (default: 'KEGG_2021_Human').
    --description STR   Description string for the EnrichR record (default 'enrichr_query').
    --output PATH       Output CSV.
    --max-retries INT   Max retries on rate limit (default 5).

Outputs:
    Combined CSV with library name, term, p-value, adj-p, overlapping genes.

Example:
    python enrichr_query.py --input genes.txt \
        --libraries KEGG_2021_Human,GO_Biological_Process_2021 \
        --output enrichr.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

try:
    import requests
except ImportError:
    sys.exit("Install requests with: pip install requests")


ENRICHR_BASE = "https://maayanlab.cloud/Enrichr"


def submit_gene_list(genes: list[str], description: str = "enrichr_query") -> str:
    """POST the gene list to EnrichR. Returns the EnrichR user-list ID."""
    payload = {
        "list": (None, "\n".join(genes)),
        "description": (None, description),
    }
    r = requests.post(f"{ENRICHR_BASE}/addList", files=payload, timeout=60)
    r.raise_for_status()
    data = r.json()
    if "userListId" not in data:
        raise RuntimeError(f"EnrichR submission failed: {data}")
    return str(data["userListId"])


def query_library(
    user_list_id: str,
    library: str,
    max_retries: int = 5,
    backoff: float = 2.0,
) -> list[list[object]]:
    """Query EnrichR for a single library with exponential-backoff retries."""
    url = f"{ENRICHR_BASE}/enrich"
    params = {"userListId": user_list_id, "backgroundType": library}

    for attempt in range(max_retries):
        r = requests.get(url, params=params, timeout=60)
        if r.status_code == 429:
            sleep = backoff ** attempt
            print(f"  rate limited, sleeping {sleep:.1f}s (attempt {attempt + 1})")
            time.sleep(sleep)
            continue
        r.raise_for_status()
        data = r.json()
        return list(data.get(library, []))

    raise RuntimeError(f"EnrichR query for {library} failed after {max_retries} retries")


def normalize_enrichr_row(library: str, row: list[object]) -> dict[str, object]:
    """EnrichR returns positional arrays. Decode to a dict by library spec.

    Layout per EnrichR docs:
    [rank, term, p_value, z_score, combined_score, overlapping_genes,
     adjusted_p_value, old_p_value, old_adjusted_p_value]
    """
    return {
        "library": library,
        "rank": row[0],
        "term": row[1],
        "p_value": row[2],
        "z_score": row[3],
        "combined_score": row[4],
        "overlapping_genes": ",".join(row[5]) if isinstance(row[5], list) else row[5],
        "adjusted_p_value": row[6],
    }


def write_csv(rows: list[dict[str, object]], output_path: str | Path) -> None:
    if not rows:
        print("  (no rows to write)")
        return
    fields = list(rows[0].keys())
    with Path(output_path).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="EnrichR ORA via REST API.")
    parser.add_argument("--input", required=True, help="Text file, one gene per line.")
    parser.add_argument("--libraries", default="KEGG_2021_Human",
                        help="Comma-separated EnrichR library names.")
    parser.add_argument("--description", default="enrichr_query")
    parser.add_argument("--output", default="enrichr_results.csv")
    parser.add_argument("--max-retries", type=int, default=5)
    args = parser.parse_args()

    genes = [g.strip() for g in Path(args.input).read_text().splitlines() if g.strip()]
    if not genes:
        sys.exit("Input file is empty")

    libraries = [lib.strip() for lib in args.libraries.split(",") if lib.strip()]
    print(f"Submitting {len(genes)} genes to EnrichR ({len(libraries)} libraries)")

    user_list_id = submit_gene_list(genes, description=args.description)
    print(f"  user_list_id: {user_list_id}")

    all_rows: list[dict[str, object]] = []
    for lib in libraries:
        print(f"Querying {lib}...")
        rows = query_library(user_list_id, lib, max_retries=args.max_retries)
        all_rows.extend(normalize_enrichr_row(lib, row) for row in rows)

    write_csv(all_rows, args.output)
    n_sig = sum(1 for r in all_rows
                if isinstance(r.get("adjusted_p_value"), (int, float))
                and r["adjusted_p_value"] < 0.05)
    print(f"✓ EnrichR query completed: {n_sig} significant terms / {args.output}")


if __name__ == "__main__":
    main()
