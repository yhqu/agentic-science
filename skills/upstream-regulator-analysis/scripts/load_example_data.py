"""Fetch example DE results for upstream-regulator analysis.

Three sources:
  - "estrogen": real DESeq2 output from estradiol-treated MCF7 (GSE51403,
    E-GEOD-51403 on EBI Expression Atlas). Expected top TF: ESR1.
  - "airway":   real DESeq2 output from dexamethasone-treated airway
    smooth muscle (GSE52778, E-GEOD-52778). Expected top TF: NR3C1.
  - "synthetic": small offline TP53-driven dataset for plumbing tests.

Example:
    python load_example_data.py --source estrogen
"""

from __future__ import annotations

import argparse
import io
import sys
from typing import Optional

try:
    import numpy as np
    import pandas as pd
    import requests
except ImportError:
    sys.exit("Install with: pip install pandas numpy requests")

try:
    from .load_de_results import load_de_results  # type: ignore
except Exception:  # pragma: no cover
    from load_de_results import load_de_results  # type: ignore


_ATLAS_FTP_BASE = "https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments"

_DATASETS = {
    "estrogen": {
        "accession": "E-GEOD-51403",
        "contrast": "g2_g1",
        "description": "Estradiol (10 nM) vs vehicle, MCF7 breast cancer cells",
        "reference": "Miano et al. 2016; GSE51403",
        "expected_tf": "ESR1",
    },
    "airway": {
        "accession": "E-GEOD-52778",
        "contrast": "g4_g3",
        "description": "Dexamethasone vs untreated, airway smooth muscle cells",
        "reference": "Himes et al. 2014; GSE52778",
        "expected_tf": "NR3C1",
    },
}


def _fetch_atlas_de(accession: str, contrast: str) -> "pd.DataFrame":
    url = f"{_ATLAS_FTP_BASE}/{accession}/{accession}-analytics.tsv"
    print(f"  fetching {url}")
    resp = requests.get(url, timeout=120)
    resp.raise_for_status()
    df = pd.read_csv(io.StringIO(resp.text), sep="\t")
    # Atlas columns look like: '{contrast}.p-value', '{contrast}.log2foldchange'
    p_col = f"{contrast}.p-value"
    lfc_col = f"{contrast}.log2foldchange"
    if p_col not in df.columns or lfc_col not in df.columns:
        raise ValueError(
            f"Expected columns {p_col!r} and {lfc_col!r} not in atlas file; "
            f"available: {list(df.columns)[:8]}…"
        )
    gene_col = "Gene Name" if "Gene Name" in df.columns else df.columns[1]
    out = pd.DataFrame({
        "gene": df[gene_col].astype(str),
        "log2FoldChange": pd.to_numeric(df[lfc_col], errors="coerce"),
        "padj": pd.to_numeric(df[p_col], errors="coerce"),
    }).dropna()
    return out


def _synthetic_tp53() -> "pd.DataFrame":
    rng = np.random.default_rng(0)
    n = 200
    targets = [
        "CDKN1A", "MDM2", "BAX", "GADD45A", "PUMA", "FAS", "BBC3", "PMAIP1",
        "TIGAR", "DDB2", "TP53I3", "RRM2B", "SESN1", "SESN2", "BTG2", "ZMAT3",
    ]
    genes = list(targets) + [f"GENE{i:04d}" for i in range(n - len(targets))]
    lfc = np.concatenate([
        rng.normal(2.5, 0.5, size=len(targets)),               # strong up
        rng.normal(0, 0.6, size=n - len(targets)),             # background
    ])
    pad = np.concatenate([
        rng.uniform(1e-30, 1e-3, size=len(targets)),
        rng.uniform(0.001, 1.0, size=n - len(targets)),
    ])
    return pd.DataFrame({"gene": genes, "log2FoldChange": lfc, "padj": pad})


def load_example_data(
    source: str = "estrogen",
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
) -> dict:
    """Return the loader output dict ready for `run_integration_workflow`."""
    if source == "synthetic":
        print("Generating synthetic TP53-driven DE…")
        df = _synthetic_tp53()
        tmp = "_synthetic_de.csv"
        df.to_csv(tmp, index=False)
        out = load_de_results(tmp, padj_threshold=padj_threshold,
                              log2fc_threshold=log2fc_threshold)
        out["metadata"] = {"source": "synthetic", "expected_tf": "TP53"}
        return out

    if source not in _DATASETS:
        raise ValueError(f"Unknown source {source!r}; choose 'estrogen', 'airway', 'synthetic'")

    cfg = _DATASETS[source]
    print(f"Loading example: {cfg['description']} ({cfg['reference']})")
    df = _fetch_atlas_de(cfg["accession"], cfg["contrast"])
    tmp = f"_example_{source}.csv"
    df.to_csv(tmp, index=False)
    out = load_de_results(tmp, padj_threshold=padj_threshold,
                          log2fc_threshold=log2fc_threshold)
    out["metadata"] = {"source": source, **cfg}
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", choices=["estrogen", "airway", "synthetic"], default="estrogen")
    parser.add_argument("--padj-thr", type=float, default=0.05)
    parser.add_argument("--log2fc-thr", type=float, default=1.0)
    args = parser.parse_args()
    out = load_example_data(args.source, args.padj_thr, args.log2fc_thr)
    print(f"✓ Example loaded: {out['n_total']} genes, expected TF "
          f"{out.get('metadata', {}).get('expected_tf', '?')}")


if __name__ == "__main__":
    main()
