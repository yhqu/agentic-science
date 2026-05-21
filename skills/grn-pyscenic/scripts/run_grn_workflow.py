"""End-to-end pySCENIC pipeline in a single function.

Runs GRNBoost2, module creation, cisTarget motif pruning, and AUCell scoring
against the cells × genes matrix the loader returns. Writes intermediate
artefacts to `output_dir` and returns a dict with every object you need for
the downstream integration and visualization scripts.

Example:
    python run_grn_workflow.py --ex-matrix ex.parquet \\
        --tf-list allTFs_hg38.txt --db-glob 'databases/*.feather' \\
        --motif-tbl motifs.tbl --out-dir scenic_results --workers 4
"""

from __future__ import annotations

import argparse
import glob
import os
import pickle
import sys
from typing import Dict

try:
    import pandas as pd
    from arboreto.algo import grnboost2
    from arboreto.utils import load_tf_names
    from pyscenic.utils import modules_from_adjacencies
    from pyscenic.prune import prune2df, df2regulons
    from pyscenic.aucell import aucell
    from ctxcore.rnkdb import FeatherRankingDatabase
except ImportError:
    sys.exit("Install with: pip install pyscenic pandas")


def run_complete_grn_workflow(
    ex_matrix: "pd.DataFrame",
    tf_list_file: str,
    database_glob: str,
    motif_annotations_file: str,
    output_dir: str = "scenic_results",
    n_workers: int = 4,
    seed: int = 42,
) -> Dict:
    """Run GRNBoost2 → modules → cisTarget → AUCell.

    Parameters mirror the standard SCENIC protocol parameters; consult
    `references/cli_walkthrough.md` for details on each stage.
    """
    os.makedirs(output_dir, exist_ok=True)

    # Stage 1 — GRNBoost2
    print("\n=== Stage 1: GRN inference (GRNBoost2) ===")
    tf_names_all = load_tf_names(tf_list_file)
    tf_names = [tf for tf in tf_names_all if tf in ex_matrix.columns]
    print(f"  TFs in expression data: {len(tf_names)}/{len(tf_names_all)}")
    print(f"  GRNBoost2 with seed={seed}; this can take 10–60 minutes")
    adjacencies = grnboost2(
        expression_data=ex_matrix,
        tf_names=tf_names,
        verbose=True,
        seed=seed,
    )
    adj_path = os.path.join(output_dir, "adjacencies.csv")
    adjacencies.to_csv(adj_path, index=False)
    print(f"  → {adj_path}")
    print(f"✓ GRN inference completed: {len(adjacencies)} TF-target pairs")

    # Stage 2 — modules
    print("\n=== Stage 2: Module construction ===")
    modules = list(modules_from_adjacencies(adjacencies, ex_matrix))
    mod_path = os.path.join(output_dir, "modules.pkl")
    with open(mod_path, "wb") as f:
        pickle.dump(modules, f)
    print(f"  → {mod_path}")
    print(f"✓ {len(modules)} modules created")

    # Stage 3 — cisTarget
    print("\n=== Stage 3: cisTarget motif pruning ===")
    db_paths = glob.glob(database_glob)
    if not db_paths:
        raise FileNotFoundError(f"No ranking databases match {database_glob!r}")
    print(f"  loading {len(db_paths)} ranking database(s)")
    dbs = [FeatherRankingDatabase(fname=p, name=os.path.basename(p)) for p in db_paths]
    print("  pruning candidate modules by motif enrichment; 30–120 minutes")
    motif_df = prune2df(dbs, modules, motif_annotations_file)
    regulons = df2regulons(motif_df)

    reg_pkl = os.path.join(output_dir, "regulons.pkl")
    with open(reg_pkl, "wb") as f:
        pickle.dump(regulons, f)
    print(f"  → {reg_pkl}")

    reg_rows = [
        {"TF": r.transcription_factor, "target": t, "weight": w, "regulon_name": r.name}
        for r in regulons for t, w in r.gene2weight.items()
    ]
    reg_csv = os.path.join(output_dir, "regulons.csv")
    pd.DataFrame(reg_rows).to_csv(reg_csv, index=False)
    print(f"  → {reg_csv}")
    print(f"✓ cisTarget pruning completed: {len(regulons)} regulons")

    # Stage 4 — AUCell
    print("\n=== Stage 4: AUCell scoring ===")
    print(f"  scoring {ex_matrix.shape[0]} cells × {len(regulons)} regulons")
    auc_matrix = aucell(ex_matrix, regulons, num_workers=n_workers)
    auc_csv = os.path.join(output_dir, "aucell_matrix.csv")
    auc_matrix.to_csv(auc_csv)
    print(f"  → {auc_csv}")

    auc_summary = pd.DataFrame({
        "regulon":       auc_matrix.columns,
        "mean_activity": auc_matrix.mean().values,
        "std_activity":  auc_matrix.std().values,
        "max_activity":  auc_matrix.max().values,
        "n_active_cells": (auc_matrix > auc_matrix.mean()).sum().values,
    }).sort_values("mean_activity", ascending=False)
    summary_csv = os.path.join(output_dir, "aucell_summary.csv")
    auc_summary.to_csv(summary_csv, index=False)
    print(f"  → {summary_csv}")
    print(f"✓ AUCell scoring completed")

    print("\n=== Pipeline complete ===")
    print(f"  {len(regulons)} regulons | {auc_matrix.shape[0]} cells × {auc_matrix.shape[1]} regulon activities")
    return {
        "adjacencies":      adjacencies,
        "modules":          modules,
        "regulons":         regulons,
        "auc_matrix":       auc_matrix,
        "auc_summary":      auc_summary,
        "motif_enrichment": motif_df,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ex-matrix", required=True,
                        help="Cells × genes DataFrame in CSV or parquet")
    parser.add_argument("--tf-list", required=True)
    parser.add_argument("--db-glob", required=True)
    parser.add_argument("--motif-tbl", required=True)
    parser.add_argument("--out-dir", default="scenic_results")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    if args.ex_matrix.endswith(".parquet"):
        ex = pd.read_parquet(args.ex_matrix)
    else:
        ex = pd.read_csv(args.ex_matrix, index_col=0)

    run_complete_grn_workflow(
        ex_matrix=ex,
        tf_list_file=args.tf_list,
        database_glob=args.db_glob,
        motif_annotations_file=args.motif_tbl,
        output_dir=args.out_dir,
        n_workers=args.workers,
        seed=args.seed,
    )


if __name__ == "__main__":
    main()
