#!/usr/bin/env python3
"""Compute the genetic-priority score and an annotation-only support score.

The ranking rule is deliberately simple and genetic-evidence-first. Four
components drive the primary score:

    1. p-value strength       weight 0.35
    2. effect size            weight 0.25
    3. variant-class support  weight 0.25  (pLoF + missense concordance)
    4. pathway convergence    weight 0.15

A small bonus (0.05) is added when the burden-derived direction agrees with
the Open Targets drug or genetic-evidence direction. Eleven additional
components — tractability, loss-of-function tolerance, tissue expression,
mouse knockout phenotypes, literature support, clinical trial precedent,
locus-to-gene colocalisation, eQTL support, and so on — are computed
purely as annotation-only context. They populate the gene card but do not
drive the rank.

This split is intentional. Past report iterations that promoted tractability
or "translational feasibility" to rank-driving components consistently
pushed well-tractable but genetically-weak hits above strong genetic
candidates. See ``references/regression-guards.md`` for the failure modes.

Example:
    python confidence_scoring.py \\
        --genebass runs/bmi/genebass_results.json \\
        --opentargets runs/bmi/opentargets.json \\
        --expression runs/bmi/expression.json \\
        --pathways runs/bmi/pathways.json \\
        --output runs/bmi/scores.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Iterable, Optional


CORE_WEIGHTS: dict[str, float] = {
    "p_value_strength": 0.35,
    "effect_size": 0.25,
    "variant_class_support": 0.25,
    "pathway_convergence": 0.15,
}

BONUS_WEIGHTS: dict[str, float] = {
    "ot_direction_concordance": 0.05,
}

ANNOTATION_WEIGHTS: dict[str, float] = {
    "ot_direction": 0.10,
    "clinical_validation": 0.18,
    "tractability": 0.10,
    "lof_tolerance": 0.10,
    "tissue_expression": 0.15,
    "mouse_phenotype": 0.10,
    "celltype_expression": 0.05,
    "l2g_coloc": 0.07,
    "eqtl_support": 0.05,
    "literature_support": 0.05,
    "clinical_trial_support": 0.05,
}

PRIORITY_THRESHOLDS: dict[str, float] = {"HIGH": 0.65, "MEDIUM": 0.40}

DISEASE_TISSUE_MAP: dict[str, list[str]] = {
    "bmi": ["adipose", "hypothalamus", "brain", "liver", "muscle", "pancreas"],
    "obesity": ["adipose", "hypothalamus", "brain", "liver", "muscle", "pancreas"],
    "alzheimer": ["brain", "cortex", "hippocampus", "microglia", "astrocyte"],
    "dementia": ["brain", "cortex", "hippocampus", "microglia", "astrocyte"],
    "diabetes": ["pancreas", "liver", "adipose", "muscle", "kidney", "islet"],
    "cholesterol": ["liver", "intestin", "adipose"],
    "ldl": ["liver", "intestin"],
    "hdl": ["liver", "intestin"],
    "blood pressure": ["kidney", "heart", "artery", "vascular"],
    "asthma": ["lung", "airway", "bronch", "immune"],
    "height": ["bone", "cartilage", "pituitary"],
    "kidney": ["kidney", "renal", "tubul"],
}


def score_p_value(pvalue: Optional[float]) -> float:
    """Convert a p-value to a 0-1 strength score using -log10 with a cap."""
    if pvalue is None or pvalue <= 0:
        return 0.0
    capped = min(pvalue, 1.0)
    log_p = -math.log10(capped)
    # 20 maps to 1.0 (p = 1e-20). Smaller log_p scales linearly.
    return min(1.0, log_p / 20.0)


def score_effect_size(beta: Optional[float]) -> float:
    """Map |BETA| to a 0-1 score with a soft cap at 1.0 SD."""
    if beta is None:
        return 0.0
    abs_beta = abs(beta)
    return min(1.0, abs_beta)


def score_variant_class_support(
    annotation: str, concordance_confidence: Optional[str]
) -> float:
    """pLoF carries more weight than missense-only; concordance boosts both."""
    base = 0.7 if annotation == "pLoF" else 0.4
    if concordance_confidence == "high":
        return min(1.0, base + 0.3)
    if concordance_confidence == "investigate":
        return max(0.0, base - 0.1)
    return base


def score_pathway_convergence(
    gene: str, pathway_clusters: dict[str, list[str]]
) -> float:
    """Reward genes that appear in multi-gene mechanism clusters."""
    count = 0
    for genes_in_cluster in pathway_clusters.values():
        if gene in genes_in_cluster and len(genes_in_cluster) > 1:
            count += 1
    return min(1.0, count / 3.0)


def score_lof_tolerance(lof_oe: Optional[float]) -> float:
    """Higher tolerance ⇒ safer inhibition target ⇒ higher annotation score."""
    if lof_oe is None:
        return 0.5
    if lof_oe >= 0.6:
        return 1.0
    if lof_oe >= 0.35:
        return 0.6
    return 0.2


def score_tractability(tractability: list[dict]) -> float:
    """Any small-molecule or antibody support produces a positive score."""
    if not tractability:
        return 0.0
    score = 0.0
    for entry in tractability:
        modality = (entry.get("modality") or "").upper()
        if not entry.get("value"):
            continue
        if modality.startswith("SM") or "SMALL" in modality:
            score = max(score, 1.0)
        elif modality.startswith("AB") or "ANTIBODY" in modality:
            score = max(score, 0.8)
        elif "PROTAC" in modality:
            score = max(score, 0.7)
        else:
            score = max(score, 0.4)
    return score


def score_tissue_expression(
    gtex: dict, phenotype: str
) -> tuple[float, Optional[str]]:
    """Score expression in disease-relevant tissues. Returns (score, top tissue)."""
    if not gtex:
        return 0.0, None
    top_tissues = gtex.get("top_tissues") or []
    if not top_tissues:
        return 0.0, None
    relevant = _disease_tissue_keywords(phenotype)
    best_tissue: Optional[str] = None
    score = 0.0
    for tissue in top_tissues:
        name = (tissue.get("tissue") or "").lower()
        tpm = tissue.get("tpm") or 0
        if any(token in name for token in relevant):
            score = max(score, min(1.0, math.log10(tpm + 1) / 2.0))
            best_tissue = best_tissue or tissue.get("tissue")
    if score == 0.0 and top_tissues:
        # No disease-relevant match — give partial credit for any expression.
        first = top_tissues[0]
        score = min(0.5, math.log10((first.get("tpm") or 0) + 1) / 2.0)
        best_tissue = first.get("tissue")
    return score, best_tissue


def _disease_tissue_keywords(phenotype: str) -> list[str]:
    """Return the configured tissue keywords for a phenotype string."""
    text = (phenotype or "").lower()
    for key, keywords in DISEASE_TISSUE_MAP.items():
        if key in text:
            return keywords
    return []


def score_drug_clinical_validation(known_drugs: list[dict]) -> float:
    """Reward genes with advanced clinical-stage drugs."""
    if not known_drugs:
        return 0.0
    phase_map = {4: 1.0, 3: 0.8, 2: 0.6, 1: 0.3}
    best = 0.0
    for drug in known_drugs:
        phase = drug.get("phase") or drug.get("maxClinicalStage") or 0
        best = max(best, phase_map.get(int(phase or 0), 0.0))
    return best


def score_mouse_phenotype(
    mouse_phenotypes: list[dict], phenotype: str
) -> float:
    """Reward mouse knockouts whose phenotype keywords match the human trait."""
    if not mouse_phenotypes:
        return 0.0
    keywords = _disease_tissue_keywords(phenotype) or [phenotype.lower()]
    matched = 0
    for entry in mouse_phenotypes:
        label = (entry.get("modelPhenotypeLabel") or "").lower()
        if any(k in label for k in keywords):
            matched += 1
    if matched == 0:
        return 0.2  # any mouse data is better than none
    return min(1.0, matched / 5.0)


def score_literature(literature_entry: Optional[dict]) -> float:
    """Convert publication count to a 0-1 score with a log-scaled cap."""
    if not literature_entry:
        return 0.0
    n_pubs = literature_entry.get("n_publications") or 0
    if n_pubs <= 0:
        return 0.0
    return min(1.0, math.log10(n_pubs + 1) / 2.5)


def determine_priority_tier(score: float) -> str:
    if score >= PRIORITY_THRESHOLDS["HIGH"]:
        return "HIGH"
    if score >= PRIORITY_THRESHOLDS["MEDIUM"]:
        return "MEDIUM"
    return "LOW"


def compute_scores(
    genebass: dict,
    opentargets: dict,
    expression: dict,
    pathways: dict,
    geneinfo: dict,
    literature: dict,
) -> dict:
    """Run every component scorer and assemble the final ranking record."""
    phenotype = genebass.get("phenotype", "")
    concordance_map = {
        c["gene"]: c.get("confidence") for c in genebass.get("concordance", [])
    }
    ot_map = {a["gene"]: a for a in opentargets.get("annotations", [])}
    expr_map = {a["gene"]: a for a in expression.get("annotations", [])}
    info_map = {a["gene"]: a for a in geneinfo.get("annotations", [])}
    lit_map = {a["gene"]: a for a in literature.get("annotations", [])}
    clusters = {
        cluster.get("name", str(idx)): cluster.get("genes", [])
        for idx, cluster in enumerate(pathways.get("mechanism_clusters", []))
    }

    score_records: list[dict] = []
    seen_genes: set[str] = set()
    # Sort so the strongest p-value wins when a gene appears in both classes.
    sorted_rows = sorted(
        genebass.get("genes", []),
        key=lambda r: r.get("Pvalue") or 1.0,
    )
    for row in sorted_rows:
        gene = row.get("gene")
        if not gene or gene in seen_genes:
            continue
        seen_genes.add(gene)
        ot_record = ot_map.get(gene, {})
        expr_record = expr_map.get(gene, {})
        info_record = info_map.get(gene, {})
        lit_record = lit_map.get(gene)
        constraint = ot_record.get("constraint", {})
        gtex = (expr_record.get("gtex") or {})

        components: dict[str, float] = {
            "p_value_strength": score_p_value(row.get("Pvalue")),
            "effect_size": score_effect_size(row.get("BETA_Burden")),
            "variant_class_support": score_variant_class_support(
                row.get("annotation", "missense|LC"),
                concordance_map.get(gene),
            ),
            "pathway_convergence": score_pathway_convergence(gene, clusters),
        }
        ot_direction_match = _direction_concordance_bonus(
            row.get("direction"),
            ot_record.get("drug_directions", {}),
            ot_record.get("genetic_directions", {}),
        )
        components["ot_direction_concordance"] = ot_direction_match

        rank_score = sum(
            components[name] * weight for name, weight in CORE_WEIGHTS.items()
        )
        rank_score += components["ot_direction_concordance"] * BONUS_WEIGHTS[
            "ot_direction_concordance"
        ]

        tissue_score, top_tissue = score_tissue_expression(gtex, phenotype)
        annotation_components: dict[str, float] = {
            "ot_direction": ot_direction_match,
            "clinical_validation": score_drug_clinical_validation(
                ot_record.get("known_drugs", [])
            ),
            "tractability": score_tractability(
                ot_record.get("tractability", [])
            ),
            "lof_tolerance": score_lof_tolerance(constraint.get("lof_oe")),
            "tissue_expression": tissue_score,
            "mouse_phenotype": score_mouse_phenotype(
                ot_record.get("mouse_phenotypes", []), phenotype
            ),
            "celltype_expression": (
                expr_record.get("cellxgene", {}).get("score", 0.0)
                if isinstance(expr_record.get("cellxgene"), dict)
                else 0.0
            ),
            "l2g_coloc": ot_record.get("l2g_score", 0.0),
            "eqtl_support": ot_record.get("eqtl_score", 0.0),
            "literature_support": score_literature(lit_record),
            "clinical_trial_support": min(
                1.0,
                (info_record.get("trials", {}).get("n_trials") or 0) / 5.0,
            ),
        }
        annotation_score = sum(
            annotation_components[name] * weight
            for name, weight in ANNOTATION_WEIGHTS.items()
        )
        rank_score = max(0.0, min(1.0, rank_score))
        annotation_score = max(0.0, min(1.0, annotation_score))

        score_records.append(
            {
                "gene": gene,
                "phenotype": phenotype,
                "direction": row.get("direction"),
                "annotation": row.get("annotation"),
                "significance_tier": row.get("significance_tier"),
                "genetic_priority_score": round(rank_score, 4),
                "annotation_support_score": round(annotation_score, 4),
                "priority": determine_priority_tier(rank_score),
                "components": {k: round(v, 4) for k, v in components.items()},
                "annotation_components": {
                    k: round(v, 4) for k, v in annotation_components.items()
                },
                "top_tissue": top_tissue,
                "pvalue": row.get("Pvalue"),
                "bonferroni_adjusted_pvalue": row.get("bonferroni_adjusted_pvalue"),
                "by_adjusted_qvalue": row.get("by_adjusted_qvalue"),
                "beta": row.get("BETA_Burden"),
            }
        )

    score_records.sort(key=lambda r: r["genetic_priority_score"], reverse=True)
    return {
        "phenotype": phenotype,
        "scores": score_records,
        "weights": {
            "core": CORE_WEIGHTS,
            "bonus": BONUS_WEIGHTS,
            "annotation": ANNOTATION_WEIGHTS,
        },
        "priority_thresholds": PRIORITY_THRESHOLDS,
        "literature_source": (
            "agent" if literature.get("annotations") else "none"
        ),
    }


def _direction_concordance_bonus(
    burden_direction: Optional[str],
    drug_directions: dict,
    genetic_directions: dict,
) -> float:
    """Score 0-1: does the OT drug or genetic direction agree with BETA?"""
    if not burden_direction or burden_direction == "unknown":
        return 0.0
    drug_dir = (drug_directions or {}).get("dominant_direction")
    gen_dir = (genetic_directions or {}).get("overall_direction")
    score = 0.0
    if drug_dir and drug_dir.lower() == burden_direction.lower():
        score = max(score, 1.0)
    if gen_dir and gen_dir.lower() == burden_direction.lower():
        score = max(score, 0.7)
    return score


def _load_json(path: Optional[Path]) -> dict:
    if path is None or not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--genebass", required=True, type=Path)
    parser.add_argument("--opentargets", type=Path)
    parser.add_argument("--expression", type=Path)
    parser.add_argument("--pathways", type=Path)
    parser.add_argument("--geneinfo", type=Path)
    parser.add_argument("--literature", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = parse_args(argv)
    genebass = _load_json(args.genebass)
    if not genebass:
        print(
            f"ERROR: genebass payload at {args.genebass} is empty",
            file=sys.stderr,
        )
        return 2
    scores = compute_scores(
        genebass=genebass,
        opentargets=_load_json(args.opentargets),
        expression=_load_json(args.expression),
        pathways=_load_json(args.pathways),
        geneinfo=_load_json(args.geneinfo),
        literature=_load_json(args.literature),
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as fh:
        json.dump(scores, fh, indent=2)
    n_high = sum(1 for r in scores["scores"] if r["priority"] == "HIGH")
    n_medium = sum(1 for r in scores["scores"] if r["priority"] == "MEDIUM")
    print(
        "SUCCESS: scored "
        f"{len(scores['scores'])} genes (HIGH={n_high}, MEDIUM={n_medium}) "
        f"-> {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
