#!/usr/bin/env python3
"""Cis-Mendelian-randomisation for TWAS-prioritised genes.

For every gene in a high-confidence TWAS / COLOC list, this script:
  1. Reads the cis-eQTL summary statistics for that gene in the focal tissue.
  2. Picks LD-pruned instruments at p < ``p-instrument`` (default 5e-8 with a
     relaxation step at 5e-6 if zero instruments survive).
  3. Looks the same SNPs up in the GWAS summary statistics.
  4. Harmonises effect alleles, drops palindromes when ``--remove-ambiguous``,
     and computes IVW, MR-Egger, weighted-median, and weighted-mode estimates
     in pure Python.
  5. Reports Cochran's Q, MR-Egger intercept p-value, and Steiger direction.

The output table is keyed by ``gene`` and consumed by
``multilayer_direction_analysis.py``.

Example:
    python scripts/mendelian_randomization.py \\
        --genes therapeutic_recommendations.csv \\
        --exposure-dir eqtl_data/GTEx_v8/ \\
        --tissue Artery_Coronary \\
        --outcome gwas_harmonized.txt \\
        --output mr_results/cis_mr.csv
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    from scipy import stats
except ImportError:
    sys.exit("Install required packages with: pip install pandas numpy scipy")


# ---------------------------------------------------------------------------
# core estimators
# ---------------------------------------------------------------------------

def _ivw(beta_x: np.ndarray, se_x: np.ndarray,
         beta_y: np.ndarray, se_y: np.ndarray) -> dict[str, float]:
    """Random-effects inverse-variance-weighted estimator."""
    wald  = beta_y / beta_x
    var_w = (se_y ** 2) / (beta_x ** 2)
    weights = 1.0 / var_w
    b = float(np.sum(wald * weights) / np.sum(weights))
    se_fe = float(math.sqrt(1.0 / np.sum(weights)))
    # Random-effects scaling (multiplicative)
    q = float(np.sum(weights * (wald - b) ** 2))
    df = len(beta_x) - 1
    phi = max(q / df, 1.0) if df > 0 else 1.0
    se = se_fe * math.sqrt(phi)
    z = b / se
    p = 2.0 * stats.norm.sf(abs(z))
    return {"b": b, "se": se, "pval": p, "Q": q, "Q_df": df,
            "Q_pval": float(1 - stats.chi2.cdf(q, df=df)) if df > 0 else float("nan")}


def _egger(beta_x: np.ndarray, se_x: np.ndarray,
           beta_y: np.ndarray, se_y: np.ndarray) -> dict[str, float]:
    """MR-Egger regression with intercept test."""
    sign = np.sign(beta_x); sign[sign == 0] = 1
    bx = beta_x * sign; by = beta_y * sign
    weights = 1.0 / (se_y ** 2)
    X = np.vstack([np.ones_like(bx), bx]).T
    W = np.diag(weights)
    beta_hat = np.linalg.solve(X.T @ W @ X, X.T @ W @ by)
    residuals = by - X @ beta_hat
    sigma2 = float(np.sum(weights * residuals ** 2) /
                   max(len(bx) - 2, 1))
    cov = sigma2 * np.linalg.inv(X.T @ W @ X)
    se_alpha = math.sqrt(cov[0, 0])
    se_beta  = math.sqrt(cov[1, 1])
    intercept_p = 2.0 * stats.norm.sf(abs(beta_hat[0] / se_alpha))
    slope_p     = 2.0 * stats.norm.sf(abs(beta_hat[1] / se_beta))
    return {
        "b": float(beta_hat[1]), "se": float(se_beta), "pval": float(slope_p),
        "intercept": float(beta_hat[0]), "intercept_se": float(se_alpha),
        "intercept_pval": float(intercept_p),
    }


def _weighted_median(beta_x: np.ndarray, se_x: np.ndarray,
                     beta_y: np.ndarray, se_y: np.ndarray) -> dict[str, float]:
    wald = beta_y / beta_x
    weights = (beta_x ** 2) / (se_y ** 2)
    order = np.argsort(wald)
    w = weights[order]; r = wald[order]
    cw = np.cumsum(w) / np.sum(w)
    median = float(np.interp(0.5, cw, r))
    # bootstrap SE
    rng = np.random.default_rng(0)
    boots = np.empty(1000)
    for i in range(1000):
        idx = rng.integers(0, len(beta_x), len(beta_x))
        w2 = (beta_x[idx] ** 2) / (se_y[idx] ** 2)
        r2 = beta_y[idx] / beta_x[idx]
        o2 = np.argsort(r2)
        cw2 = np.cumsum(w2[o2]) / np.sum(w2[o2])
        boots[i] = np.interp(0.5, cw2, r2[o2])
    se = float(np.std(boots, ddof=1))
    z = median / se if se > 0 else 0.0
    p = 2.0 * stats.norm.sf(abs(z))
    return {"b": median, "se": se, "pval": float(p)}


def _weighted_mode(beta_x: np.ndarray, se_x: np.ndarray,
                   beta_y: np.ndarray, se_y: np.ndarray,
                   bandwidth: float = 1.0) -> dict[str, float]:
    wald = beta_y / beta_x
    weights = (beta_x ** 2) / (se_y ** 2)
    h = bandwidth * (4.0 / (3.0 * len(wald))) ** 0.2 * np.std(wald, ddof=1)
    grid = np.linspace(np.min(wald), np.max(wald), 1024)
    dens = np.zeros_like(grid)
    for r, w in zip(wald, weights):
        dens += w * np.exp(-0.5 * ((grid - r) / h) ** 2) / (h * math.sqrt(2 * math.pi))
    mode = float(grid[np.argmax(dens)])
    # crude SE: bootstrap
    rng = np.random.default_rng(0)
    boots = np.empty(500)
    for i in range(500):
        idx = rng.integers(0, len(wald), len(wald))
        r2 = wald[idx]; w2 = weights[idx]
        d2 = np.zeros_like(grid)
        for r, w in zip(r2, w2):
            d2 += w * np.exp(-0.5 * ((grid - r) / h) ** 2)
        boots[i] = grid[np.argmax(d2)]
    se = float(np.std(boots, ddof=1))
    z = mode / se if se > 0 else 0.0
    p = 2.0 * stats.norm.sf(abs(z))
    return {"b": mode, "se": se, "pval": float(p)}


def _steiger(beta_x: np.ndarray, se_x: np.ndarray, n_x: float,
             beta_y: np.ndarray, se_y: np.ndarray, n_y: float) -> dict[str, float]:
    r2x = float(np.sum(beta_x ** 2 / (beta_x ** 2 + se_x ** 2 * n_x)))
    r2y = float(np.sum(beta_y ** 2 / (beta_y ** 2 + se_y ** 2 * n_y)))
    correct = r2x > r2y
    return {"r2_exposure": r2x, "r2_outcome": r2y,
            "correct_direction": bool(correct)}


# ---------------------------------------------------------------------------
# instrument selection
# ---------------------------------------------------------------------------

def _select_instruments(
    eqtl: pd.DataFrame, *, p_thresh: float, r2_thresh: float,
) -> pd.DataFrame:
    """Pick LD-pruned instruments at ``p < p_thresh``.

    A proper LD-clumping step requires PLINK; here we approximate by removing
    SNPs within 1 Mb of a kept SNP. Document the limitation in the report.
    """
    cands = eqtl.loc[eqtl["P"] < p_thresh].sort_values("P").copy()
    kept_idx: list[int] = []
    for idx, row in cands.iterrows():
        too_close = any(
            abs(cands.loc[k, "BP"] - row["BP"]) < 1_000_000
            and cands.loc[k, "CHR"] == row["CHR"]
            for k in kept_idx
        )
        if not too_close:
            kept_idx.append(idx)
    return cands.loc[kept_idx]


def _harmonise(exposure: pd.DataFrame, outcome: pd.DataFrame) -> pd.DataFrame:
    """Align effect alleles between exposure (eQTL) and outcome (GWAS)."""
    df = exposure.merge(outcome, on="SNP", suffixes=("_x", "_y"))
    flip = (df["A1_x"].str.upper() == df["A2_y"].str.upper()) \
        & (df["A2_x"].str.upper() == df["A1_y"].str.upper())
    matching = (df["A1_x"].str.upper() == df["A1_y"].str.upper()) \
        & (df["A2_x"].str.upper() == df["A2_y"].str.upper())
    df = df.loc[flip | matching].copy()
    df.loc[flip, "BETA_y"] *= -1
    return df


# ---------------------------------------------------------------------------
# per-gene driver
# ---------------------------------------------------------------------------

def cis_mr_for_gene(
    gene: str,
    eqtl: pd.DataFrame,
    gwas: pd.DataFrame,
    *,
    p_instrument: float = 5e-8,
    relax_threshold: float = 5e-6,
    remove_ambiguous: bool = True,
) -> dict[str, object] | None:
    """Run cis-MR for one gene; returns None if fewer than 3 instruments."""
    instr = _select_instruments(eqtl, p_thresh=p_instrument, r2_thresh=0.001)
    if len(instr) < 3:
        instr = _select_instruments(eqtl, p_thresh=relax_threshold,
                                    r2_thresh=0.001)
        if len(instr) < 3:
            return None

    harm = _harmonise(instr, gwas)
    if remove_ambiguous:
        ambig = ((harm["A1_x"].str.upper() == "A") & (harm["A2_x"].str.upper() == "T")) \
            | ((harm["A1_x"].str.upper() == "T") & (harm["A2_x"].str.upper() == "A")) \
            | ((harm["A1_x"].str.upper() == "C") & (harm["A2_x"].str.upper() == "G")) \
            | ((harm["A1_x"].str.upper() == "G") & (harm["A2_x"].str.upper() == "C"))
        harm = harm.loc[~ambig]
    if len(harm) < 3:
        return None

    bx = harm["BETA_x"].to_numpy(float); sx = harm["SE_x"].to_numpy(float)
    by = harm["BETA_y"].to_numpy(float); sy = harm["SE_y"].to_numpy(float)
    n_x = float(harm["N_x"].median()) if "N_x" in harm else float("nan")
    n_y = float(harm["N_y"].median()) if "N_y" in harm else float("nan")

    ivw      = _ivw(bx, sx, by, sy)
    egger    = _egger(bx, sx, by, sy)
    wm       = _weighted_median(bx, sx, by, sy)
    wmode    = _weighted_mode(bx, sx, by, sy)
    steiger  = _steiger(bx, sx, n_x, by, sy, n_y) if not math.isnan(n_x + n_y) else \
               {"r2_exposure": float("nan"), "r2_outcome": float("nan"),
                "correct_direction": None}

    return {
        "gene": gene, "n_instruments": int(len(harm)),
        "ivw_b": ivw["b"], "ivw_se": ivw["se"], "ivw_p": ivw["pval"],
        "egger_b": egger["b"], "egger_se": egger["se"], "egger_p": egger["pval"],
        "egger_intercept": egger["intercept"],
        "egger_intercept_p": egger["intercept_pval"],
        "wm_b": wm["b"], "wm_se": wm["se"], "wm_p": wm["pval"],
        "wmode_b": wmode["b"], "wmode_se": wmode["se"], "wmode_p": wmode["pval"],
        "Q": ivw["Q"], "Q_pval": ivw["Q_pval"],
        "steiger_correct_direction": steiger["correct_direction"],
        "steiger_r2_exposure": steiger["r2_exposure"],
        "steiger_r2_outcome": steiger["r2_outcome"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--genes", type=Path, required=True,
                        help="CSV with at least a 'gene' column")
    parser.add_argument("--exposure-dir", type=Path, required=True,
                        help="Directory of per-gene eQTL summary statistics")
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--outcome", type=Path, required=True,
                        help="GWAS summary statistics (TSV from validate step)")
    parser.add_argument("--p-instrument", type=float, default=5e-8)
    parser.add_argument("--relax-threshold", type=float, default=5e-6)
    parser.add_argument("--remove-ambiguous", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    print("=== cis Mendelian randomisation ===")
    genes = pd.read_csv(args.genes)["gene"].dropna().astype(str).unique()
    gwas = pd.read_csv(args.outcome, sep="\t")
    gwas = gwas.rename(columns={"A1": "A1", "A2": "A2"})  # explicit

    rows = []
    for gene in genes:
        eqtl_file = args.exposure_dir / args.tissue / f"{gene}.eqtl.txt"
        if not eqtl_file.exists():
            print(f"  [{gene}] eQTL file missing — skipping")
            continue
        eqtl = pd.read_csv(eqtl_file, sep="\t")
        res = cis_mr_for_gene(
            gene, eqtl, gwas,
            p_instrument=args.p_instrument,
            relax_threshold=args.relax_threshold,
            remove_ambiguous=args.remove_ambiguous,
        )
        if res is None:
            print(f"  [{gene}] <3 valid instruments — skipping")
            continue
        print(f"  [{gene}] IVW b={res['ivw_b']:+.3f}, p={res['ivw_p']:.2e}, "
              f"n={res['n_instruments']}")
        rows.append(res)

    out = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    print(f"✓ cis-MR completed: {len(out):,} genes / {args.output}")


if __name__ == "__main__":
    main()
