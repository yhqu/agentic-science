"""Query Open Targets for target-level annotations: tractability, drugs, constraint.

Inputs:  list of gene symbols.
Output:  DataFrame with per-gene druggability score, known drugs, tractability bucket.
Example:
    python query_opentargets.py --genes TGFB1,COL1A1,IL6 --output ot.csv
"""

from __future__ import annotations

import argparse
import sys
import time
from typing import Dict, List, Optional

try:
    import pandas as pd
    import requests
except ImportError:
    sys.exit("Install with: pip install requests pandas")

OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
REQUEST_DELAY = 0.5


def query_graphql(query: str, variables: Optional[Dict] = None) -> Optional[Dict]:
    try:
        r = requests.post(OT_GRAPHQL_URL,
                          json={"query": query, "variables": variables or {}},
                          timeout=30)
        time.sleep(REQUEST_DELAY)
        if r.status_code != 200:
            return None
        return r.json()
    except Exception:
        return None


def resolve_gene_to_ensembl(gene_symbol: str) -> Optional[str]:
    """Resolve a symbol to its Ensembl gene ID."""
    query = """
    query Search($q: String!) {
      search(queryString: $q, entityNames: ["target"]) {
        hits { id name entity }
      }
    }
    """
    data = query_graphql(query, {"q": gene_symbol})
    if not data:
        return None
    hits = data.get("data", {}).get("search", {}).get("hits", [])
    for h in hits:
        if h.get("entity") == "target" and h.get("name", "").upper() == gene_symbol.upper():
            return h.get("id")
    return hits[0].get("id") if hits else None


def query_target_info(ensembl_id: str) -> Optional[Dict]:
    """Tractability, known drugs, and constraint for one target."""
    query = """
    query Target($id: String!) {
      target(ensemblId: $id) {
        id approvedSymbol approvedName
        tractability { label modality value }
        knownDrugs(size: 25) { rows { phase drug { id name } disease { name } } }
        constraint { constraintType score }
        safetyLiabilities { event biosamples { tissueLabel } }
      }
    }
    """
    data = query_graphql(query, {"id": ensembl_id})
    if not data:
        return None
    return data.get("data", {}).get("target")


def _empty_annotation(gene: str) -> Dict:
    return {
        "gene": gene, "ensembl_id": None, "approved_name": "",
        "tractability_score": 0.0, "tractability_categories": "",
        "n_known_drugs": 0, "max_phase": 0,
        "loeuf": float("nan"), "n_safety_liabilities": 0,
        "druggability_score": 0.0,
    }


def _compute_druggability(tractability: List[Dict],
                            known_drugs: List[Dict],
                            constraint: List[Dict]) -> float:
    """Convex score over tractability + drugs + constraint."""
    score = 0.0
    if tractability:
        positives = sum(1 for t in tractability if t.get("value"))
        score += 0.4 * min(positives / 5, 1.0)
    if known_drugs:
        phases = [int(d.get("phase") or 0) for d in known_drugs]
        max_phase = max(phases) if phases else 0
        score += 0.3 * min(max_phase / 4, 1.0)
    if constraint:
        loeuf = next((c.get("score") for c in constraint
                      if c.get("constraintType") == "lof"), None)
        if loeuf is not None:
            loeuf_norm = max(0, 1 - float(loeuf))
            score += 0.3 * loeuf_norm
    return float(min(score, 1.0))


def _parse_target_info(gene: str, info: Optional[Dict]) -> Dict:
    if info is None:
        return _empty_annotation(gene)

    tract = info.get("tractability", []) or []
    tract_pos = [t for t in tract if t.get("value")]
    drugs = (info.get("knownDrugs") or {}).get("rows", []) or []
    constraint = info.get("constraint") or []
    safety = info.get("safetyLiabilities") or []
    phases = [int(d.get("phase") or 0) for d in drugs]
    loeuf = next((c.get("score") for c in constraint
                  if c.get("constraintType") == "lof"), float("nan"))

    return {
        "gene": gene,
        "ensembl_id": info.get("id"),
        "approved_name": info.get("approvedName", ""),
        "tractability_score": len(tract_pos) / max(len(tract), 1),
        "tractability_categories": ",".join(sorted({t["modality"] for t in tract_pos})),
        "n_known_drugs": len(drugs),
        "max_phase": max(phases) if phases else 0,
        "loeuf": float(loeuf) if loeuf is not None else float("nan"),
        "n_safety_liabilities": len(safety),
        "druggability_score": _compute_druggability(tract, drugs, constraint),
    }


def query_target_annotations(gene_list: List[str], verbose: bool = True) -> pd.DataFrame:
    """Run resolve → info per gene; returns a wide DataFrame."""
    rows = []
    for g in gene_list:
        eid = resolve_gene_to_ensembl(g)
        if not eid:
            rows.append(_empty_annotation(g))
            continue
        info = query_target_info(eid)
        rows.append(_parse_target_info(g, info))
        if verbose:
            print(f"  {g}: druggability {rows[-1]['druggability_score']:.2f} "
                  f"(drugs={rows[-1]['n_known_drugs']}, phase={rows[-1]['max_phase']})")
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--genes", required=True, help="comma-separated gene symbols")
    parser.add_argument("--output", required=True, help="CSV output path")
    args = parser.parse_args()

    gene_list = [g.strip() for g in args.genes.split(",") if g.strip()]
    df = query_target_annotations(gene_list)
    df.to_csv(args.output, index=False)
    print(f"✓ Wrote {args.output} ({df.shape[0]} rows)")


if __name__ == "__main__":
    main()
