"""Ligand–receptor analysis via LIANA (multi-method consensus).

Inputs:  AnnData with cell type and condition columns.
Outputs: dict with `all`, `disease_specific`, and `network_summary`.
Example:
    python ligand_receptor.py --input adata.h5ad --output-dir results \\
        --celltype-key cell_type --condition-key condition --n-perms 100
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, TYPE_CHECKING

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")

if TYPE_CHECKING:
    from anndata import AnnData


def _find_column(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    for c in candidates:
        if c in df.columns:
            return c
    return None


def _detect_condition_labels(conditions: List[str]) -> tuple:
    """Heuristic: detect disease vs control label from a list of conditions."""
    healthy_kw = ("healthy", "control", "normal", "ctrl", "wt", "wildtype", "untreated")
    disease = [c for c in conditions if not any(k in c.lower() for k in healthy_kw)]
    control = [c for c in conditions if any(k in c.lower() for k in healthy_kw)]
    if disease and control:
        return disease[0], control[0]
    sorted_c = sorted(conditions)
    return sorted_c[0], sorted_c[-1]


def _subsample(adata: "AnnData", celltype_key: str, max_cells_per_type: int) -> "AnnData":
    """Subsample cells uniformly within each cell type."""
    keep = []
    rng = np.random.default_rng(42)
    for ct in adata.obs[celltype_key].unique():
        cells = adata.obs_names[adata.obs[celltype_key].astype(str) == str(ct)]
        if len(cells) > max_cells_per_type:
            keep.extend(rng.choice(cells, max_cells_per_type, replace=False))
        else:
            keep.extend(cells)
    return adata[keep, :].copy()


def _merge_minor_celltypes(adata: "AnnData", celltype_key: str, max_celltypes: int) -> "AnnData":
    """Merge least-abundant cell types into 'Other' when count exceeds max."""
    counts = adata.obs[celltype_key].value_counts()
    if len(counts) <= max_celltypes:
        return adata
    keep_types = counts.index[:max_celltypes].tolist()
    new_col = adata.obs[celltype_key].astype(str).where(
        adata.obs[celltype_key].isin(keep_types), "Other"
    )
    adata.obs[celltype_key] = new_col.astype("category")
    return adata


def run_liana_methods(
    adata: "AnnData",
    celltype_key: str = "cell_type",
    n_perms: int = 100,
) -> pd.DataFrame:
    """Run LIANA's consensus across multiple LR methods."""
    try:
        import liana as li
    except ImportError:
        sys.exit("Install with: pip install liana")

    li.mt.rank_aggregate(
        adata,
        groupby=celltype_key,
        resource_name="consensus",
        expr_prop=0.1,
        verbose=False,
        n_perms=n_perms,
        seed=42,
    )
    if "liana_res" not in adata.uns:
        raise RuntimeError("LIANA did not populate adata.uns['liana_res']")
    return adata.uns["liana_res"].copy()


def get_consensus_ranking(lr_df: pd.DataFrame) -> pd.DataFrame:
    """Pick the best available consensus column."""
    df = lr_df.copy()
    consensus_col = _find_column(df, ["magnitude_rank", "consensus_rank", "rank_aggregate"])
    if consensus_col and df[consensus_col].notna().any():
        df["consensus_rank"] = df[consensus_col]
    else:
        spec = _find_column(df, ["specificity_rank", "lr_means", "expr_prod"])
        if spec is not None:
            df["consensus_rank"] = df[spec].rank()
        else:
            df["consensus_rank"] = np.arange(1, df.shape[0] + 1)
    return df.sort_values("consensus_rank")


def compare_conditions(
    adata: "AnnData",
    celltype_key: str,
    condition_key: str,
    n_perms: int,
) -> Dict[str, pd.DataFrame]:
    """Run LIANA separately per condition and return the per-condition tables."""
    out: Dict[str, pd.DataFrame] = {}
    for c in adata.obs[condition_key].astype(str).unique():
        sub = adata[adata.obs[condition_key].astype(str) == c].copy()
        if sub.obs[celltype_key].nunique() < 2:
            print(f"  skipping LIANA for {c}: only one cell type")
            continue
        print(f"  running LIANA for condition {c} ({sub.n_obs} cells)")
        df = run_liana_methods(sub, celltype_key=celltype_key, n_perms=n_perms)
        df = get_consensus_ranking(df)
        df["condition"] = c
        out[c] = df
    return out


def identify_disease_lr_pairs(
    per_condition: Dict[str, pd.DataFrame],
    disease: str,
    control: str,
    top_k: int = 500,
) -> pd.DataFrame:
    """Interactions ranked highly in disease but not control."""
    if disease not in per_condition or control not in per_condition:
        return pd.DataFrame()
    d = per_condition[disease].copy()
    c = per_condition[control].copy()
    src = _find_column(d, ["source", "sender", "ligand_celltype"])
    tgt = _find_column(d, ["target", "receiver", "receptor_celltype"])
    lig = _find_column(d, ["ligand_complex", "ligand"])
    rec = _find_column(d, ["receptor_complex", "receptor"])
    if None in (src, tgt, lig, rec):
        return pd.DataFrame()

    def _key(df):
        return df[src].astype(str) + "|" + df[tgt].astype(str) + "|" + df[lig].astype(str) + "|" + df[rec].astype(str)

    d["lr_key"] = _key(d)
    c["lr_key"] = _key(c)
    d_top = d.nsmallest(top_k, "consensus_rank")
    c_top = c.nsmallest(top_k, "consensus_rank")
    disease_specific = d_top[~d_top["lr_key"].isin(c_top["lr_key"])]
    return disease_specific.reset_index(drop=True)


def _build_network_summary(lr_df: pd.DataFrame, celltype_key: str) -> Dict:
    """Per-cell-type sender/receiver counts."""
    src = _find_column(lr_df, ["source", "sender", "ligand_celltype"])
    tgt = _find_column(lr_df, ["target", "receiver", "receptor_celltype"])
    if src is None or tgt is None:
        return {}
    senders = lr_df[src].value_counts().to_dict()
    receivers = lr_df[tgt].value_counts().to_dict()
    return {"senders": senders, "receivers": receivers}


def _print_network_summary(summary: Dict) -> None:
    if not summary:
        return
    print("  sender counts:")
    for ct, n in list(summary["senders"].items())[:5]:
        print(f"    {ct}: {n}")
    print("  receiver counts:")
    for ct, n in list(summary["receivers"].items())[:5]:
        print(f"    {ct}: {n}")


def run_lr_analysis(
    adata: "AnnData",
    celltype_key: str = "cell_type",
    condition_key: str = "condition",
    max_celltypes: int = 20,
    max_cells_per_type: int = 2000,
    n_perms: int = 100,
    output_dir: str = "results",
) -> Dict:
    """Full LIANA pipeline with subsampling, per-condition runs, and disease delta."""
    adata = _merge_minor_celltypes(adata.copy(), celltype_key, max_celltypes)
    adata = _subsample(adata, celltype_key, max_cells_per_type)
    print(f"LIANA input: {adata.n_obs} cells × {adata.n_vars} genes, "
          f"{adata.obs[celltype_key].nunique()} cell types, "
          f"{adata.obs[condition_key].nunique()} conditions")

    all_df = run_liana_methods(adata, celltype_key=celltype_key, n_perms=n_perms)
    all_df = get_consensus_ranking(all_df)
    summary = _build_network_summary(all_df, celltype_key)
    _print_network_summary(summary)

    per_cond = compare_conditions(adata, celltype_key, condition_key, n_perms=n_perms)
    if per_cond:
        conditions = list(per_cond.keys())
        disease, control = _detect_condition_labels(conditions)
        print(f"  treating `{disease}` as disease, `{control}` as control")
        disease_specific = identify_disease_lr_pairs(per_cond, disease, control)
    else:
        disease_specific = pd.DataFrame()

    out = {"all": all_df, "disease_specific": disease_specific,
           "network_summary": summary, "per_condition": per_cond}

    if output_dir:
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        all_df.to_csv(Path(output_dir) / "lr_interactions.csv", index=False)
        if not disease_specific.empty:
            disease_specific.to_csv(Path(output_dir) / "lr_disease_specific.csv", index=False)
        print(f"  ✓ wrote LR results to {output_dir}")

    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help=".h5ad input")
    parser.add_argument("--output-dir", default="results")
    parser.add_argument("--celltype-key", default="cell_type")
    parser.add_argument("--condition-key", default="condition")
    parser.add_argument("--max-celltypes", type=int, default=20)
    parser.add_argument("--max-cells-per-type", type=int, default=2000)
    parser.add_argument("--n-perms", type=int, default=100)
    args = parser.parse_args()

    import scanpy as sc
    adata = sc.read_h5ad(args.input)
    run_lr_analysis(
        adata,
        celltype_key=args.celltype_key,
        condition_key=args.condition_key,
        max_celltypes=args.max_celltypes,
        max_cells_per_type=args.max_cells_per_type,
        n_perms=args.n_perms,
        output_dir=args.output_dir,
    )


if __name__ == "__main__":
    main()
