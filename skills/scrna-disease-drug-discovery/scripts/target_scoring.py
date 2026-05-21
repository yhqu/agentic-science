"""Composite target scoring with adaptive reweighting and convergence bonus.

Combines per-component scores into a single composite priority. Use
`score_targets_simple` for the default pipeline; `score_targets` is the
detailed variant exposing every weight and contribution.

Inputs:  dict with `de`, `pathway`, `lr`, `genetic` (and optional `ot_annotations`).
Output:  DataFrame ranked by composite_score with priority tier.
Example:
    python target_scoring.py --de-dir results --pathway-dir results \\
        --lr-csv results/lr_disease_specific.csv \\
        --genetic-csv results/genetic_summary.csv \\
        --output results/ranked_targets.csv
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")


_DEFAULT_WEIGHTS = {
    "de": 0.20,
    "pathway": 0.15,
    "lr": 0.15,
    "celltype_specificity": 0.10,
    "genetic": 0.25,
    "druggability": 0.15,
}


def _find_column(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    for c in candidates:
        if c in df.columns:
            return c
    return None


def _score_de(gene: str, de_results: Dict[str, pd.DataFrame],
              disease_context: Optional[Dict]) -> float:
    """−log10(padj) × |log2FC|, summed across cell types with multi-CT bonus."""
    score = 0.0
    n_celltypes = 0
    for ct, df in de_results.items():
        row = df[df["gene"] == gene]
        if row.empty:
            continue
        padj = float(row["padj"].iloc[0]) if pd.notna(row["padj"].iloc[0]) else 1
        lfc = float(row["log2FoldChange"].iloc[0]) if pd.notna(row["log2FoldChange"].iloc[0]) else 0
        if padj < 0.05 and abs(lfc) > 0.25:
            score += -np.log10(max(padj, 1e-300)) * min(abs(lfc), 5)
            n_celltypes += 1
    # cap raw, then add multi-celltype bonus, normalise
    score = min(score / 50, 1.0)
    if n_celltypes >= 3:
        score = min(score * 1.15, 1.0)
    return float(score)


def _score_pathway(gene: str, pathway_results: Dict,
                    disease_context: Optional[Dict]) -> float:
    """Sum of |NES| across enriched pathways containing the gene."""
    if not pathway_results or "gsea" not in pathway_results:
        return 0.0
    score = 0.0
    n_hits = 0
    for ct, df in pathway_results["gsea"].items():
        sig = df[df["fdr"] < 0.05]
        for _, row in sig.iterrows():
            le = str(row.get("leading_edge", ""))
            if gene in le:
                score += abs(float(row.get("nes", 0)))
                n_hits += 1
    return float(min(score / 10, 1.0))


def _score_lr(gene: str, lr_results: Dict, disease_context: Optional[Dict]) -> float:
    """Membership in disease-specific L–R pairs with cross-compartment bonus."""
    if not lr_results or "disease_specific" not in lr_results:
        return 0.0
    df = lr_results["disease_specific"]
    if df.empty:
        return 0.0
    lig_col = _find_column(df, ["ligand_complex", "ligand"])
    rec_col = _find_column(df, ["receptor_complex", "receptor"])
    if not lig_col or not rec_col:
        return 0.0
    hits = df[(df[lig_col].astype(str).str.contains(gene, na=False))
              | (df[rec_col].astype(str).str.contains(gene, na=False))]
    if hits.empty:
        return 0.0
    rank_col = _find_column(hits, ["consensus_rank"])
    if rank_col is None:
        return min(len(hits) / 100, 1.0)
    best_rank = float(hits[rank_col].min())
    return float(max(0.0, min(1.0, 1 - best_rank / max(len(df), 1))))


def _score_celltype_specificity(gene: str,
                                  de_results: Dict[str, pd.DataFrame],
                                  disease_context: Optional[Dict]) -> float:
    """Tau-like specificity across cell types where the gene is DE."""
    effects = []
    for ct, df in de_results.items():
        row = df[df["gene"] == gene]
        if row.empty:
            continue
        lfc = float(row["log2FoldChange"].iloc[0]) if pd.notna(row["log2FoldChange"].iloc[0]) else 0
        padj = float(row["padj"].iloc[0]) if pd.notna(row["padj"].iloc[0]) else 1
        if padj < 0.05:
            effects.append(abs(lfc))
    if not effects:
        return 0.0
    eff = np.asarray(effects)
    tau = (1 - eff / max(eff.max(), 1e-9)).sum() / max(len(eff) - 1, 1)
    # Tau closer to 1 = more specific; we want some specificity but not extreme.
    return float(min(1.0 - tau * 0.5, 1.0))


def _score_genetic(gene: str, genetic_results: Dict) -> float:
    if not genetic_results or "summary" not in genetic_results:
        return 0.0
    df = genetic_results["summary"]
    row = df[df["gene"] == gene]
    if row.empty:
        return 0.0
    return float(row["genetic_score"].iloc[0])


def _score_druggability(gene: str, ot_annotations: Optional[pd.DataFrame]) -> float:
    if ot_annotations is None or ot_annotations.empty:
        return 0.0
    row = ot_annotations[ot_annotations["gene"] == gene]
    if row.empty:
        return 0.0
    return float(row["druggability_score"].iloc[0])


def _adaptive_reweight(weights: Dict[str, float],
                        availability: Dict[str, bool]) -> Dict[str, float]:
    """Redistribute the weights of unavailable components."""
    available_total = sum(w for k, w in weights.items() if availability.get(k, True))
    if available_total == 0:
        return weights
    return {k: (w / available_total if availability.get(k, True) else 0.0)
            for k, w in weights.items()}


def _tier(score: float) -> str:
    if score >= 0.55:
        return "HIGH"
    if score >= 0.35:
        return "MEDIUM"
    return "LOW"


def score_targets(
    de_results: Dict[str, pd.DataFrame],
    pathway_results: Optional[Dict],
    lr_results: Optional[Dict],
    genetic_results: Optional[Dict],
    ot_annotations: Optional[pd.DataFrame] = None,
    disease_context: Optional[Dict] = None,
    weights: Optional[Dict[str, float]] = None,
    candidate_genes: Optional[List[str]] = None,
) -> pd.DataFrame:
    """Detailed scorer with explicit components and weights."""
    weights = {**_DEFAULT_WEIGHTS, **(weights or {})}
    if candidate_genes is None:
        candidate_genes = sorted({
            g for df in de_results.values() for g in df["gene"].tolist()
        })

    availability = {
        "de": bool(de_results),
        "pathway": bool(pathway_results),
        "lr": bool(lr_results and not lr_results.get("disease_specific", pd.DataFrame()).empty),
        "celltype_specificity": bool(de_results),
        "genetic": bool(genetic_results),
        "druggability": ot_annotations is not None and not ot_annotations.empty,
    }
    weights = _adaptive_reweight(weights, availability)

    rows: List[Dict] = []
    for gene in candidate_genes:
        sde  = _score_de(gene, de_results, disease_context)
        spath = _score_pathway(gene, pathway_results, disease_context)
        slr   = _score_lr(gene, lr_results, disease_context)
        sct   = _score_celltype_specificity(gene, de_results, disease_context)
        sgen  = _score_genetic(gene, genetic_results)
        sdrug = _score_druggability(gene, ot_annotations)

        composite = (
            weights["de"] * sde
            + weights["pathway"] * spath
            + weights["lr"] * slr
            + weights["celltype_specificity"] * sct
            + weights["genetic"] * sgen
            + weights["druggability"] * sdrug
        )
        convergence = bool(sgen > 0 and sde > 0)
        if convergence:
            composite = min(composite * 1.2, 1.0)
        rows.append({
            "gene": gene,
            "de_score": sde,
            "pathway_score": spath,
            "lr_score": slr,
            "celltype_specificity_score": sct,
            "genetic_score": sgen,
            "druggability_score": sdrug,
            "composite_score": composite,
            "convergence_bonus": convergence,
            "priority": _tier(composite),
        })

    df = pd.DataFrame(rows).sort_values("composite_score", ascending=False).reset_index(drop=True)
    print(
        f"Target scoring complete! {df.shape[0]} targets scored, "
        f"{int((df['priority'] == 'HIGH').sum())} HIGH, "
        f"{int((df['priority'] == 'MEDIUM').sum())} MEDIUM, "
        f"{int((df['priority'] == 'LOW').sum())} LOW"
    )
    return df


def score_targets_simple(results: Dict, disease_context: Optional[Dict] = None) -> pd.DataFrame:
    """Convenience wrapper accepting a dict of named result sets."""
    de = results.get("de", {})
    pathway = results.get("pathway")
    lr = results.get("lr")
    genetic = results.get("genetic")
    ot_annotations = results.get("ot_annotations")
    if ot_annotations is None:
        try:
            from query_opentargets import query_target_annotations
            top = sorted({g for df in de.values() for g in df["gene"].tolist()})[:20]
            if top:
                ot_annotations = query_target_annotations(top, verbose=False)
        except Exception as exc:
            print(f"  could not query Open Targets annotations: {exc}")
            ot_annotations = None
    return score_targets(de, pathway, lr, genetic, ot_annotations,
                          disease_context=disease_context)


def generate_target_cards(scores_df: pd.DataFrame,
                            ot_annotations: Optional[pd.DataFrame] = None,
                            top_n: int = 20) -> List[Dict]:
    """Per-target evidence cards (JSON-ready)."""
    cards: List[Dict] = []
    for _, row in scores_df.head(top_n).iterrows():
        card = row.to_dict()
        if ot_annotations is not None and not ot_annotations.empty:
            ann = ot_annotations[ot_annotations["gene"] == row["gene"]]
            if not ann.empty:
                card["approved_name"] = ann["approved_name"].iloc[0]
                card["n_known_drugs"] = int(ann["n_known_drugs"].iloc[0])
                card["max_phase"] = int(ann["max_phase"].iloc[0])
        cards.append(card)
    return cards


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--de-dir", required=True, help="dir containing de_results_*.csv")
    parser.add_argument("--pathway-dir", default=None, help="dir containing pathway_enrichment_*.csv")
    parser.add_argument("--lr-csv", default=None)
    parser.add_argument("--genetic-csv", default=None)
    parser.add_argument("--ot-csv", default=None)
    parser.add_argument("--output", required=True)
    parser.add_argument("--cards-output", default=None)
    args = parser.parse_args()

    de_results: Dict[str, pd.DataFrame] = {}
    for csv in Path(args.de_dir).glob("de_results_*.csv"):
        ct = csv.stem.replace("de_results_", "").replace("_", " ")
        de_results[ct] = pd.read_csv(csv)

    pathway_results = None
    if args.pathway_dir:
        gsea = {}
        for csv in Path(args.pathway_dir).glob("pathway_enrichment_*.csv"):
            ct = csv.stem.replace("pathway_enrichment_", "").replace("_", " ")
            gsea[ct] = pd.read_csv(csv)
        pathway_results = {"gsea": gsea}

    lr_results = None
    if args.lr_csv and Path(args.lr_csv).exists():
        lr_results = {"disease_specific": pd.read_csv(args.lr_csv)}

    genetic_results = None
    if args.genetic_csv and Path(args.genetic_csv).exists():
        genetic_results = {"summary": pd.read_csv(args.genetic_csv)}

    ot_annotations = pd.read_csv(args.ot_csv) if args.ot_csv else None

    df = score_targets(de_results, pathway_results, lr_results, genetic_results, ot_annotations)
    df.to_csv(args.output, index=False)
    print(f"✓ Wrote {args.output}")

    if args.cards_output:
        cards = generate_target_cards(df, ot_annotations=ot_annotations)
        Path(args.cards_output).write_text(json.dumps(cards, indent=2, default=str))
        print(f"✓ Wrote {args.cards_output}")


if __name__ == "__main__":
    main()
