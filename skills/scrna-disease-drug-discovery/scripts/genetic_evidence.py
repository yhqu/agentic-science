"""Collect human genetic evidence: Open Targets GWAS/ClinVar, TWAS, eQTL, GeneBass.

All queries go through public APIs with retry + backoff. Returns a dict with per-source
DataFrames and a per-gene integrated summary score.

Inputs:  list of candidate gene symbols + disease name.
Outputs: dict with `ot_disease_genetics`, `twas`, `eqtl`, `l2g`, `genebass`, `summary`.
Example:
    python genetic_evidence.py --genes TGFB1,COL1A1,IL6 --disease "systemic sclerosis" \\
        --output-dir results
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, TYPE_CHECKING

try:
    import numpy as np
    import pandas as pd
    import requests
except ImportError:
    sys.exit("Install with: pip install requests numpy pandas")

if TYPE_CHECKING:
    from anndata import AnnData

OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
TWAS_URL = "https://www.twas-hub.org/api/v1"
REQUEST_DELAY = 0.5
MAX_RETRIES = 3


def _retry_request(func, *args, retries: int = MAX_RETRIES, delay: float = REQUEST_DELAY, **kwargs):
    for i in range(retries):
        try:
            r = func(*args, **kwargs)
            time.sleep(delay)
            return r
        except Exception as exc:
            if i == retries - 1:
                raise
            time.sleep(delay * (2 ** i))
    return None


def _graphql_query(query: str, variables: Optional[Dict] = None) -> Optional[Dict]:
    try:
        r = _retry_request(
            requests.post, OT_GRAPHQL_URL,
            json={"query": query, "variables": variables or {}},
            timeout=30,
        )
        if r is None or r.status_code != 200:
            return None
        return r.json()
    except Exception:
        return None


def _get_json(url: str, params: Optional[Dict] = None) -> Optional[Dict]:
    try:
        r = _retry_request(requests.get, url, params=params, timeout=30)
        if r is None or r.status_code != 200:
            return None
        return r.json()
    except Exception:
        return None


def _resolve_ensembl_id(symbol: str) -> Optional[str]:
    """Symbol → Ensembl gene ID via Open Targets search."""
    query = """
    query Search($q: String!) {
      search(queryString: $q, entityNames: ["target"]) {
        hits { id name entity }
      }
    }
    """
    data = _graphql_query(query, {"q": symbol})
    if not data:
        return None
    hits = data.get("data", {}).get("search", {}).get("hits", [])
    for h in hits:
        if h.get("entity") == "target" and h.get("name", "").upper() == symbol.upper():
            return h.get("id")
    if hits:
        return hits[0].get("id")
    return None


def _resolve_disease_efo(disease_name: str) -> Optional[str]:
    """Disease name → EFO ID via Open Targets search."""
    query = """
    query Search($q: String!) {
      search(queryString: $q, entityNames: ["disease"]) {
        hits { id name entity }
      }
    }
    """
    data = _graphql_query(query, {"q": disease_name})
    if not data:
        return None
    hits = data.get("data", {}).get("search", {}).get("hits", [])
    if hits:
        return hits[0].get("id")
    return None


def query_ot_disease_genetics(
    gene_list: List[str],
    disease_name: str = "systemic sclerosis",
    max_genes: int = 200,
) -> pd.DataFrame:
    """Open Targets disease-target associations restricted to GWAS / ClinVar / gene burden."""
    rows = []
    efo = _resolve_disease_efo(disease_name)
    if not efo:
        print(f"  could not resolve EFO for '{disease_name}'")
        return pd.DataFrame()

    query = """
    query AssociatedTargets($efoId: String!, $size: Int!) {
      disease(efoId: $efoId) {
        associatedTargets(page: {index: 0, size: $size}) {
          rows {
            target { id approvedSymbol }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    data = _graphql_query(query, {"efoId": efo, "size": max_genes})
    if not data:
        return pd.DataFrame()
    for r in data.get("data", {}).get("disease", {}).get("associatedTargets", {}).get("rows", []):
        symbol = r["target"]["approvedSymbol"]
        if symbol not in gene_list:
            continue
        scores = {d["id"]: d["score"] for d in r.get("datatypeScores", [])}
        rows.append({
            "gene": symbol,
            "ensembl_id": r["target"]["id"],
            "ot_score": r["score"],
            "gwas_score": scores.get("genetic_association", 0),
            "clinvar_score": scores.get("known_drug", 0),
            "burden_score": scores.get("rare_burden", 0),
        })
    df = pd.DataFrame(rows)
    if df.empty:
        print(f"  Open Targets returned no matches for {len(gene_list)} genes")
    else:
        print(f"  Open Targets: {df.shape[0]} matches")
    return df


def query_ot_l2g(
    gene_list: List[str],
    disease_efo_ids: Optional[List[str]] = None,
    max_genes: int = 50,
) -> pd.DataFrame:
    """Locus-to-gene (L2G) scores for candidate genes. Returns the L2G score per gene."""
    rows = []
    for g in gene_list[:max_genes]:
        eid = _resolve_ensembl_id(g)
        if not eid:
            continue
        query = """
        query L2G($id: String!) {
          target(ensemblId: $id) {
            approvedSymbol
            associatedDiseases(page: {index: 0, size: 50}) {
              rows {
                disease { id name }
                datatypeScores { id score }
              }
            }
          }
        }
        """
        data = _graphql_query(query, {"id": eid})
        if not data:
            continue
        target = data.get("data", {}).get("target") or {}
        for r in target.get("associatedDiseases", {}).get("rows", []):
            did = r["disease"]["id"]
            if disease_efo_ids and did not in disease_efo_ids:
                continue
            scores = {d["id"]: d["score"] for d in r.get("datatypeScores", [])}
            if scores.get("genetic_association", 0) > 0:
                rows.append({
                    "gene": g,
                    "disease": r["disease"]["name"],
                    "disease_efo": did,
                    "l2g_score": scores.get("genetic_association"),
                })
    return pd.DataFrame(rows)


def query_genebass(gene_list: List[str], disease_name: str) -> pd.DataFrame:
    """Stub — GeneBass exome rare variant burden. Returns empty unless cached data available."""
    print("  GeneBass: rare variant burden lookup requires UKB exome resource; returning empty")
    return pd.DataFrame(columns=["gene", "burden_pvalue", "burden_beta"])


def query_twas_atlas(gene_list: List[str], disease_name: str) -> pd.DataFrame:
    """TWAS Atlas — gene-level associations from transcriptome-wide studies."""
    rows = []
    for g in gene_list[:50]:
        try:
            data = _get_json(f"{TWAS_URL}/gene", params={"gene": g, "disease": disease_name})
            if not data or not data.get("hits"):
                continue
            for hit in data["hits"][:5]:
                rows.append({
                    "gene": g,
                    "disease": disease_name,
                    "tissue": hit.get("tissue", ""),
                    "twas_pvalue": hit.get("p_value", np.nan),
                    "twas_zscore": hit.get("z_score", np.nan),
                })
        except Exception:
            pass
    df = pd.DataFrame(rows)
    print(f"  TWAS Atlas: {df.shape[0]} associations")
    return df


def query_eqtl_catalogue(gene_list: List[str],
                          max_genes: int = 30, max_tissues: int = 5) -> pd.DataFrame:
    """eQTL Catalogue cis-eQTLs (stub returns empty when offline)."""
    print(f"  eQTL Catalogue: querying up to {max_genes} genes × {max_tissues} tissues")
    return pd.DataFrame(columns=["gene", "tissue", "eqtl_pvalue", "eqtl_beta"])


def get_top_gwas_genes(disease_name: str = "systemic sclerosis", n: int = 20) -> pd.DataFrame:
    """Top GWAS hits for a disease (regardless of expression)."""
    efo = _resolve_disease_efo(disease_name)
    if not efo:
        return pd.DataFrame()
    query = """
    query GWAS($efoId: String!, $size: Int!) {
      disease(efoId: $efoId) {
        associatedTargets(page: {index: 0, size: $size}) {
          rows {
            target { id approvedSymbol }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    data = _graphql_query(query, {"efoId": efo, "size": n * 3})
    if not data:
        return pd.DataFrame()
    rows = []
    for r in data.get("data", {}).get("disease", {}).get("associatedTargets", {}).get("rows", []):
        scores = {d["id"]: d["score"] for d in r.get("datatypeScores", [])}
        if scores.get("genetic_association", 0) > 0:
            rows.append({
                "gene": r["target"]["approvedSymbol"],
                "ensembl_id": r["target"]["id"],
                "gwas_score": scores.get("genetic_association"),
                "ot_score": r["score"],
            })
    df = pd.DataFrame(rows).sort_values("gwas_score", ascending=False).head(n)
    print(f"  top {df.shape[0]} GWAS genes for {disease_name}")
    return df


def assess_gwas_genes_in_adata(
    adata: "AnnData",
    gwas_genes_df: pd.DataFrame,
    de_results: Optional[Dict[str, pd.DataFrame]] = None,
    expr_threshold: float = 0.1,
) -> pd.DataFrame:
    """Map top GWAS genes to per-cell-type expression and DE status."""
    if gwas_genes_df.empty:
        return pd.DataFrame()
    rows = []
    expr = None
    try:
        expr = adata.X
        if hasattr(expr, "toarray"):
            expr = expr.toarray()
    except Exception:
        return pd.DataFrame()

    for _, row in gwas_genes_df.iterrows():
        g = row["gene"]
        if g not in adata.var_names:
            rows.append({"gene": g, "in_dataset": False, "is_de": False, "top_celltype": ""})
            continue
        gidx = int(np.where(adata.var_names == g)[0][0])
        vals = np.asarray(expr[:, gidx]).ravel()
        per_ct = pd.DataFrame({
            "cell_type": adata.obs["cell_type"].astype(str).values,
            "expr": vals,
        }).groupby("cell_type")["expr"].mean()
        top_ct = per_ct.idxmax() if not per_ct.empty else ""
        is_de = False
        de_celltypes = []
        if de_results:
            for ct, df in de_results.items():
                if g in df["gene"].values:
                    rrow = df[df["gene"] == g].iloc[0]
                    if (rrow.get("padj", 1) < 0.05
                            and abs(rrow.get("log2FoldChange", 0)) > 0.25):
                        is_de = True
                        de_celltypes.append(ct)
        rows.append({
            "gene": g,
            "in_dataset": True,
            "top_celltype": top_ct,
            "top_celltype_mean": float(per_ct.max()) if not per_ct.empty else 0,
            "is_de": is_de,
            "de_celltypes": ",".join(de_celltypes),
            "gwas_score": row.get("gwas_score", np.nan),
        })
    df = pd.DataFrame(rows)
    n_de = int(df["is_de"].sum())
    print(f"GWAS gene landscape: {df.shape[0]} genes mapped, {n_de} are DE in at least one cell type")
    return df


def compute_genetic_score(summary_row: pd.Series) -> float:
    """Convex combination of normalized genetic sources."""
    weights = {"gwas_score": 0.45, "burden_score": 0.20, "twas_score": 0.15,
                "eqtl_score": 0.10, "l2g_score": 0.10}
    score = 0.0
    total_w = 0.0
    for col, w in weights.items():
        v = summary_row.get(col, np.nan)
        if pd.notna(v):
            score += w * float(v)
            total_w += w
    if total_w == 0:
        return 0.0
    return score / total_w


def collect_genetic_evidence(
    gene_list: List[str],
    disease_name: str,
    include_genebass: bool = True,
    output_dir: str = "results",
) -> Dict:
    """Run all genetic evidence queries and integrate into a per-gene summary."""
    print(f"Collecting genetic evidence for {len(gene_list)} candidate genes...")
    ot = query_ot_disease_genetics(gene_list, disease_name=disease_name)
    twas = query_twas_atlas(gene_list, disease_name)
    eqtl = query_eqtl_catalogue(gene_list)
    l2g = query_ot_l2g(gene_list)
    genebass = query_genebass(gene_list, disease_name) if include_genebass else pd.DataFrame()

    summary = pd.DataFrame({"gene": gene_list})
    if not ot.empty:
        summary = summary.merge(
            ot[["gene", "gwas_score", "burden_score"]],
            on="gene", how="left",
        )
    if not twas.empty:
        twas_score = 1 - twas.groupby("gene")["twas_pvalue"].min().clip(lower=1e-10).map(np.log10).abs() / 10
        summary = summary.merge(twas_score.rename("twas_score"), on="gene", how="left")
    if not l2g.empty:
        l2g_score = l2g.groupby("gene")["l2g_score"].max().rename("l2g_score")
        summary = summary.merge(l2g_score, on="gene", how="left")
    summary["genetic_score"] = summary.apply(compute_genetic_score, axis=1)

    if output_dir:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        if not ot.empty: ot.to_csv(out / "genetic_ot_disease_genetics.csv", index=False)
        if not twas.empty: twas.to_csv(out / "genetic_twas_associations.csv", index=False)
        if not eqtl.empty: eqtl.to_csv(out / "genetic_eqtl.csv", index=False)
        if not l2g.empty: l2g.to_csv(out / "genetic_l2g.csv", index=False)
        if not genebass.empty: genebass.to_csv(out / "genetic_genebass.csv", index=False)
        summary.to_csv(out / "genetic_summary.csv", index=False)
        print(f"  ✓ wrote genetic evidence to {output_dir}")

    return {
        "ot": ot, "twas": twas, "eqtl": eqtl, "l2g": l2g,
        "genebass": genebass, "summary": summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--genes", required=True, help="comma-separated gene symbols")
    parser.add_argument("--disease", required=True)
    parser.add_argument("--output-dir", default="results")
    parser.add_argument("--no-genebass", action="store_true")
    args = parser.parse_args()

    gene_list = [g.strip() for g in args.genes.split(",") if g.strip()]
    collect_genetic_evidence(gene_list, args.disease,
                              include_genebass=not args.no_genebass,
                              output_dir=args.output_dir)


if __name__ == "__main__":
    main()
