#!/usr/bin/env python3
"""Annotate a gene list with Open Targets Platform GraphQL evidence.

For every gene in the input ``genebass_results.json`` payload, this script
resolves the HGNC symbol to an Ensembl gene identifier (Open Targets'
primary key) and then issues a single comprehensive GraphQL query that
returns:

  - genetic constraint (loss-of-function observed/expected ratio)
  - tractability per modality (small molecule, antibody, PROTAC, other)
  - Reactome pathway memberships with top-level term
  - mouse knockout phenotypes
  - known drugs with phase, actionType, and indication

The script wraps the network calls in retry-with-backoff to handle HTTP
429 rate limits, applies a small inter-request delay, and parallelises
gene resolution. The output JSON is consumed by ``confidence_scoring.py``
and by every downstream report-rendering step.

See ``references/opentargets-graphql.md`` for the query templates,
example variables, and field interpretation.

Example:
    python query_opentargets.py \\
        --input runs/bmi/genebass_results.json \\
        --output runs/bmi/opentargets.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Iterable, Optional

try:
    import requests
except ImportError:
    print(
        "ERROR: requests is required. Install with `pip install requests`.",
        file=sys.stderr,
    )
    sys.exit(1)


OT_API = "https://api.platform.opentargets.org/api/v4/graphql"
REQUEST_DELAY = 0.2
MAX_RETRIES = 3
DEFAULT_WORKERS = 4

SEARCH_QUERY = """
query SearchGene($symbol: String!) {
  search(queryString: $symbol, entityNames: ["target"], page: {index: 0, size: 5}) {
    hits {
      id
      name
      object {
        ... on Target {
          id
          approvedSymbol
        }
      }
    }
  }
}
"""

GENE_INFO_QUERY = """
query GeneInfo($id: String!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    approvedName
    biotype

    geneticConstraint {
      constraintType
      exp
      obs
      score
      oe
      oeLower
      oeUpper
    }

    tractability {
      modality
      label
      value
    }

    pathways {
      pathway
      pathwayId
      topLevelTerm
    }

    mousePhenotypes {
      modelPhenotypeLabel
      modelPhenotypeClasses { label }
      targetInModel
      targetInModelMgiId
    }

    drugAndClinicalCandidates {
      count
      rows {
        id
        maxClinicalStage
        drug {
          id
          name
          drugType
          mechanismsOfAction {
            rows { mechanismOfAction actionType }
          }
        }
        diseases {
          diseaseFromSource
          disease { id name }
        }
      }
    }
  }
}
"""


def query_graphql(query: str, variables: dict[str, Any]) -> Optional[dict]:
    """POST a GraphQL query with retry on rate-limit and transient errors."""
    for attempt in range(MAX_RETRIES):
        try:
            resp = requests.post(
                OT_API,
                json={"query": query, "variables": variables},
                headers={"Content-Type": "application/json"},
                timeout=30,
            )
            if resp.status_code == 429:
                wait = 2 ** attempt
                print(
                    f"  rate-limited, waiting {wait}s...",
                    file=sys.stderr,
                )
                time.sleep(wait)
                continue
            resp.raise_for_status()
            payload = resp.json()
            if "errors" in payload:
                print(
                    f"  GraphQL errors: {payload['errors']}",
                    file=sys.stderr,
                )
                return None
            return payload.get("data")
        except requests.exceptions.RequestException as exc:
            if attempt < MAX_RETRIES - 1:
                time.sleep(2 ** attempt)
                continue
            print(f"  request failed: {exc}", file=sys.stderr)
            return None
    return None


def resolve_symbol(symbol: str) -> Optional[str]:
    """Return the Ensembl ID for an HGNC symbol, or ``None`` if unmatched."""
    data = query_graphql(SEARCH_QUERY, {"symbol": symbol})
    if not data:
        return None
    hits = data.get("search", {}).get("hits", []) or []
    for hit in hits:
        obj = hit.get("object") or {}
        approved = (obj.get("approvedSymbol") or "").upper()
        if approved == symbol.upper():
            return obj.get("id")
    if hits:
        return (hits[0].get("object") or {}).get("id")
    return None


def fetch_gene_info(ensembl_id: str) -> Optional[dict]:
    """Pull the comprehensive target record."""
    data = query_graphql(GENE_INFO_QUERY, {"id": ensembl_id})
    if not data:
        return None
    return data.get("target")


def summarise_drugs(rows: list[dict]) -> tuple[list[dict], dict]:
    """Flatten the drug payload and infer a dominant actionType direction."""
    summarised: list[dict] = []
    action_counts: dict[str, int] = {}
    for row in rows or []:
        drug = row.get("drug") or {}
        moa_rows = ((drug.get("mechanismsOfAction") or {}).get("rows") or [])
        action_types = [m.get("actionType") for m in moa_rows if m.get("actionType")]
        diseases = [
            (d.get("disease") or {}).get("name")
            for d in (row.get("diseases") or [])
        ]
        for action in action_types:
            action_counts[action] = action_counts.get(action, 0) + 1
        summarised.append(
            {
                "name": drug.get("name"),
                "phase": row.get("maxClinicalStage"),
                "drug_type": drug.get("drugType"),
                "action_types": action_types,
                "indications": [d for d in diseases if d],
            }
        )
    dominant: Optional[str] = None
    if action_counts:
        dominant_action = max(action_counts.items(), key=lambda kv: kv[1])[0]
        if dominant_action.upper() in {"INHIBITOR", "ANTAGONIST"}:
            dominant = "inhibit"
        elif dominant_action.upper() in {"AGONIST", "ACTIVATOR"}:
            dominant = "activate"
        else:
            dominant = "modulator"
    return summarised, {
        "dominant_direction": dominant,
        "action_counts": action_counts,
    }


def summarise_constraint(rows: list[dict]) -> dict:
    """Pull the LoF observed/expected metric and a tolerance label."""
    lof_row = next(
        (r for r in rows or [] if (r.get("constraintType") or "") == "lof"),
        None,
    )
    if not lof_row:
        return {}
    lof_oe = lof_row.get("oe")
    if lof_oe is None:
        tolerance = "unknown"
    elif lof_oe >= 0.6:
        tolerance = "tolerant"
    elif lof_oe >= 0.35:
        tolerance = "intermediate"
    else:
        tolerance = "intolerant"
    return {
        "lof_oe": lof_oe,
        "lof_oe_lower": lof_row.get("oeLower"),
        "lof_oe_upper": lof_row.get("oeUpper"),
        "lof_tolerance": tolerance,
    }


def build_annotation(symbol: str, target: dict) -> dict:
    """Project the GraphQL response into our internal schema."""
    drugs, drug_directions = summarise_drugs(
        ((target.get("drugAndClinicalCandidates") or {}).get("rows") or [])
    )
    return {
        "gene": symbol,
        "ensembl_id": target.get("id"),
        "approved_name": target.get("approvedName"),
        "biotype": target.get("biotype"),
        "constraint": summarise_constraint(target.get("geneticConstraint")),
        "tractability": target.get("tractability") or [],
        "pathways": [
            {
                "name": p.get("pathway"),
                "id": p.get("pathwayId"),
                "top_level_term": p.get("topLevelTerm"),
            }
            for p in (target.get("pathways") or [])
        ],
        "mouse_phenotypes": [
            {
                "modelPhenotypeLabel": p.get("modelPhenotypeLabel"),
                "classes": [
                    c.get("label")
                    for c in (p.get("modelPhenotypeClasses") or [])
                    if c.get("label")
                ],
            }
            for p in (target.get("mousePhenotypes") or [])
        ],
        "known_drugs": drugs,
        "drug_directions": drug_directions,
        "genetic_directions": {"overall_direction": None},
    }


def annotate_one(symbol: str) -> Optional[dict]:
    """Resolve and fetch a single gene with rate-limit-aware backoff."""
    ensembl_id = resolve_symbol(symbol)
    if not ensembl_id:
        return {"gene": symbol, "error": "symbol_not_resolved"}
    time.sleep(REQUEST_DELAY)
    target = fetch_gene_info(ensembl_id)
    if not target:
        return {"gene": symbol, "ensembl_id": ensembl_id, "error": "no_target_payload"}
    return build_annotation(symbol, target)


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Path to genebass_results.json (or compatible) with a 'genes' list",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Path to write the per-gene annotation payload",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=DEFAULT_WORKERS,
        help=f"Parallel worker count (default {DEFAULT_WORKERS})",
    )
    parser.add_argument(
        "--max-genes",
        type=int,
        default=0,
        help="Cap the number of genes queried (0 = all)",
    )
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = parse_args(argv)
    if not args.input.exists():
        print(f"ERROR: input {args.input} does not exist", file=sys.stderr)
        return 2

    with args.input.open("r", encoding="utf-8") as fh:
        payload = json.load(fh)

    genes: list[str] = []
    seen: set[str] = set()
    for row in payload.get("genes", []):
        gene = row.get("gene")
        if gene and gene not in seen:
            seen.add(gene)
            genes.append(gene)
    if args.max_genes > 0:
        genes = genes[: args.max_genes]

    if not genes:
        print("ERROR: input payload has no genes to annotate", file=sys.stderr)
        return 3

    annotations: list[dict] = []
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = {pool.submit(annotate_one, gene): gene for gene in genes}
        for future in as_completed(futures):
            result = future.result()
            if result:
                annotations.append(result)

    annotations.sort(key=lambda a: a.get("gene", ""))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as fh:
        json.dump({"annotations": annotations}, fh, indent=2)

    n_ok = sum(1 for a in annotations if "error" not in a)
    print(
        "SUCCESS: annotated "
        f"{n_ok}/{len(annotations)} genes (errors={len(annotations) - n_ok}) "
        f"-> {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
