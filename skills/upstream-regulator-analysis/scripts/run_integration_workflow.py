"""Orchestrator: ChIP-Atlas peak enrichment × DE → ranked upstream regulators.

Imports helpers from two sibling skills (``chip-atlas-peak-enrichment`` for
the enrichment API, ``chip-atlas-target-genes`` for per-TF target downloads)
to avoid code duplication. The novel integration step — Fisher's test on
target × DE overlap, directional concordance, combined regulatory score —
lives in ``score_regulons.py``.

Example:
    python run_integration_workflow.py --de de.csv --genome hg38 \\
        --out-dir regulator_results --max-tfs 10
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from typing import Optional

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install pandas numpy")


def _import_sibling_modules():
    """Locate ``chip-atlas-peak-enrichment`` and ``chip-atlas-target-genes`` siblings."""
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    repo = os.path.dirname(here)
    pe   = os.path.join(repo, "chip-atlas-peak-enrichment", "scripts")
    tg   = os.path.join(repo, "chip-atlas-target-genes", "scripts")
    for p in (pe, tg):
        if not os.path.isdir(p):
            raise ImportError(
                f"Sibling skill not found at {p}. Install both "
                "chip-atlas-peak-enrichment and chip-atlas-target-genes."
            )
    sys.path.insert(0, pe)
    sys.path.insert(0, tg)
    try:
        from run_enrichment_workflow import run_enrichment_workflow as run_enrichment  # type: ignore
        from download_target_genes import check_antigen_available, download_target_genes  # type: ignore
    finally:
        if pe in sys.path: sys.path.remove(pe)
        if tg in sys.path: sys.path.remove(tg)
    return run_enrichment, check_antigen_available, download_target_genes


def _aggregate_enriched_tfs(enrichment_up, enrichment_down,
                             max_tfs: int = 10,
                             min_qvalue: float = 0.05) -> "pd.DataFrame":
    """Combine up + down enrichment outputs, best q-value per unique TF."""
    rows = []
    for direction, res in (("up", enrichment_up), ("down", enrichment_down)):
        if res is None:
            continue
        df = res.get("enrichment_results") if isinstance(res, dict) else res
        if df is None or len(df) == 0:
            continue
        for _, r in df.iterrows():
            rows.append({
                "antigen":     r.get("antigen") or r.get("Antigen"),
                "best_qvalue": float(r.get("qvalue", r.get("q-value", 1.0))),
                "best_fe":     float(r.get("fold_enrichment", r.get("FE", 0.0))),
                "direction":   direction,
            })
    if not rows:
        return pd.DataFrame(columns=["antigen", "best_qvalue", "best_fe", "source"])

    all_df = pd.DataFrame(rows)
    grouped = (
        all_df
        .sort_values("best_qvalue")
        .groupby("antigen", as_index=False)
        .agg({"best_qvalue": "min", "best_fe": "max",
              "direction": lambda s: "both" if s.nunique() > 1 else s.iloc[0]})
        .rename(columns={"direction": "source"})
    )
    out = grouped[grouped["best_qvalue"] < min_qvalue].sort_values("best_qvalue").head(max_tfs)
    return out.reset_index(drop=True)


def run_integration_workflow(
    de_data: dict,
    genome: str = "hg38",
    antigen_class: str = "TFs and others",
    cell_class: str = "All cell types",
    threshold: int = 50,
    distance: int = 5,
    max_tfs: int = 10,
    min_enrichment_qvalue: float = 0.05,
    min_targets_overlap: int = 3,
    output_dir: str = "regulator_results",
) -> dict:
    """Run the full integration. See `references/methods.md`."""
    os.makedirs(output_dir, exist_ok=True)
    print("\n" + "=" * 60)
    print("  UPSTREAM REGULATOR ANALYSIS")
    print("  ChIP-Atlas peak enrichment × DE results")
    print("=" * 60)

    run_enrichment, check_antigen_available, download_target_genes = _import_sibling_modules()

    enrichment_up = enrichment_down = None
    if len(de_data["de_up"]) >= 3:
        print(f"\n[1/4] peak enrichment for {len(de_data['de_up'])} up-regulated genes")
        try:
            enrichment_up = run_enrichment(
                gene_list=de_data["de_up"], genome=genome,
                antigen_class=antigen_class, cell_class=cell_class,
                threshold=threshold,
                output_dir=os.path.join(output_dir, "_enrichment_up"),
            )
        except Exception as exc:
            print(f"  up-enrichment failed: {exc}")
    else:
        print(f"\n[1/4] skipping up enrichment ({len(de_data['de_up'])} genes < 3)")

    if enrichment_up is not None:
        time.sleep(5)

    if len(de_data["de_down"]) >= 3:
        print(f"\n[2/4] peak enrichment for {len(de_data['de_down'])} down-regulated genes")
        try:
            enrichment_down = run_enrichment(
                gene_list=de_data["de_down"], genome=genome,
                antigen_class=antigen_class, cell_class=cell_class,
                threshold=threshold,
                output_dir=os.path.join(output_dir, "_enrichment_down"),
            )
        except Exception as exc:
            print(f"  down-enrichment failed: {exc}")
    else:
        print(f"\n[2/4] skipping down enrichment ({len(de_data['de_down'])} genes < 3)")

    if enrichment_up is None and enrichment_down is None:
        raise RuntimeError(
            "Both enrichment analyses failed — need ≥3 DE genes per direction"
        )

    print("\n[3/4] aggregating enriched TFs")
    top_tfs = _aggregate_enriched_tfs(
        enrichment_up, enrichment_down,
        max_tfs=max_tfs, min_qvalue=min_enrichment_qvalue,
    )
    if len(top_tfs) == 0:
        raise RuntimeError(
            f"No TFs reached q < {min_enrichment_qvalue}. Relax threshold or supply more DE genes."
        )
    print(f"  {len(top_tfs)} TFs to investigate")
    for _, r in top_tfs.head(5).iterrows():
        print(f"    {r['antigen']:12s}  q={r['best_qvalue']:.2e}  FE={r['best_fe']:.1f}  ({r['source']})")

    print(f"\n[4/4] downloading per-TF target gene lists")
    targets = {}
    for i, (_, tf) in enumerate(top_tfs.iterrows(), 1):
        tf_name = tf["antigen"]
        print(f"  [{i}/{len(top_tfs)}] {tf_name}")
        if not check_antigen_available(tf_name, genome=genome, distance=distance):
            print(f"    no target data; skipping")
            continue
        try:
            summary_df, _ = download_target_genes(tf_name, genome=genome, distance=distance)
            targets[tf_name] = summary_df
        except Exception as exc:
            print(f"    download failed: {exc}")
    if not targets:
        raise RuntimeError("Could not download target data for any TF")

    print(f"\n  scoring {len(targets)} TFs")
    try:
        from .score_regulons import score_regulons  # type: ignore
    except Exception:
        from score_regulons import score_regulons  # type: ignore
    scores = score_regulons(top_tfs, targets, de_data, min_targets_overlap=min_targets_overlap)

    params = {
        "genome": genome,
        "antigen_class": antigen_class,
        "cell_class": cell_class,
        "threshold": threshold,
        "distance_kb": distance,
        "max_tfs": max_tfs,
        "min_enrichment_qvalue": min_enrichment_qvalue,
        "min_targets_overlap": min_targets_overlap,
        "padj_threshold": de_data["thresholds"]["padj_threshold"],
        "log2fc_threshold": de_data["thresholds"]["log2fc_threshold"],
    }
    metadata = {
        "n_de_up":            de_data["n_up"],
        "n_de_down":          de_data["n_down"],
        "n_de_total":         de_data["n_up"] + de_data["n_down"],
        "n_background":       de_data["n_total"],
        "n_tfs_enriched":     int(len(top_tfs)),
        "n_tfs_with_targets": int(len(targets)),
        "n_tfs_scored":       int(len(scores)),
    }

    results = {
        "regulon_scores":         scores,
        "enrichment_results_up":  enrichment_up,
        "enrichment_results_down": enrichment_down,
        "top_tfs":                top_tfs,
        "target_gene_data":       targets,
        "de_data":                de_data,
        "parameters":             params,
        "metadata":               metadata,
    }
    print("\n✓ Integration analysis completed successfully!")
    if len(scores):
        top = scores.iloc[0]
        print(f"  Top regulator: {top['tf']} (score={top['regulatory_score']:.1f}, {top['direction']})")
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--de", required=True, help="Path to DE results CSV/TSV")
    parser.add_argument("--genome", default="hg38")
    parser.add_argument("--cell-class", default="All cell types")
    parser.add_argument("--antigen-class", default="TFs and others")
    parser.add_argument("--threshold", type=int, default=50)
    parser.add_argument("--distance", type=int, default=5)
    parser.add_argument("--max-tfs", type=int, default=10)
    parser.add_argument("--min-enrichment-qvalue", type=float, default=0.05)
    parser.add_argument("--out-dir", default="regulator_results")
    parser.add_argument("--padj-thr", type=float, default=0.05)
    parser.add_argument("--log2fc-thr", type=float, default=1.0)
    args = parser.parse_args()

    try:
        from .load_de_results import load_de_results  # type: ignore
    except Exception:
        from load_de_results import load_de_results  # type: ignore
    de_data = load_de_results(args.de,
                              padj_threshold=args.padj_thr,
                              log2fc_threshold=args.log2fc_thr)
    run_integration_workflow(
        de_data,
        genome=args.genome,
        antigen_class=args.antigen_class,
        cell_class=args.cell_class,
        threshold=args.threshold,
        distance=args.distance,
        max_tfs=args.max_tfs,
        min_enrichment_qvalue=args.min_enrichment_qvalue,
        output_dir=args.out_dir,
    )


if __name__ == "__main__":
    main()
