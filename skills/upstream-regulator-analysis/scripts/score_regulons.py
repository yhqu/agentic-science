"""Score TF regulons by joining ChIP-Atlas targets with DE results.

For each enriched TF: intersect its targets with DE genes, run a Fisher
exact test for over-representation, compute directional concordance, and
combine into a regulatory score. The novel integration logic that turns
two independent evidence streams into one ranked list.

See ``references/methods.md`` for the formula and assumptions.
"""

from __future__ import annotations

import sys
from typing import Dict

try:
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact
except ImportError:
    sys.exit("Install with: pip install pandas numpy scipy")


def score_regulons(
    top_tfs: "pd.DataFrame",
    target_gene_data: Dict[str, "pd.DataFrame"],
    de_data: dict,
    min_targets_overlap: int = 3,
) -> "pd.DataFrame":
    """Return a TF table ranked by combined regulatory score.

    Parameters
    ----------
    top_tfs : DataFrame
        Output of `_aggregate_enriched_tfs`; columns include
        ``antigen``, ``best_qvalue``, ``best_fe``, ``source``.
    target_gene_data : dict
        Mapping TF symbol → target gene summary table (must contain a gene
        column, typically ``gene``).
    de_data : dict
        Loader output: keys ``de_up``, ``de_down``, ``background_genes``.
    min_targets_overlap : int
        Minimum number of DE genes overlapping the TF's targets to bother
        scoring it (default 3).
    """
    de_up_set = set(de_data["de_up"])
    de_down_set = set(de_data["de_down"])
    de_set = de_up_set | de_down_set
    background_set = set(de_data["background_genes"])
    n_background = len(background_set)
    n_de = len(de_set)

    rows = []
    for _, tf in top_tfs.iterrows():
        tf_name = tf["antigen"]
        chip_q = float(tf["best_qvalue"])
        chip_fe = float(tf["best_fe"])
        source = tf.get("source", "both")

        if tf_name not in target_gene_data:
            continue
        df = target_gene_data[tf_name]
        if df is None or len(df) == 0:
            continue
        gene_col = "gene" if "gene" in df.columns else df.columns[0]
        targets_all = set(df[gene_col].astype(str).tolist())
        targets_bg = targets_all & background_set
        if not targets_bg:
            continue

        n_up   = len(targets_bg & de_up_set)
        n_down = len(targets_bg & de_down_set)
        n_de_t = n_up + n_down
        if n_de_t < min_targets_overlap:
            continue

        # Fisher's exact test (TF-bound × DE) — one-sided "greater"
        a = n_de_t
        b = len(targets_bg) - n_de_t
        c = n_de - n_de_t
        d = max(n_background - len(targets_bg) - c, 0)
        odds, pval = fisher_exact([[a, b], [c, d]], alternative="greater")

        # Directional concordance
        dominant = max(n_up, n_down)
        concordance = (dominant / n_de_t) if n_de_t else 0.0
        if n_up > n_down:
            direction = "activator"
        elif n_down > n_up:
            direction = "repressor"
        else:
            direction = "mixed"
        if concordance <= 0.6:
            direction = "mixed"

        log_fisher = -np.log10(pval + 1e-300)
        log_chip   = -np.log10(chip_q + 1e-300)
        score = log_fisher * concordance * log_chip

        rows.append({
            "tf": tf_name,
            "regulatory_score": round(score, 2),
            "fisher_pvalue": pval,
            "fisher_odds_ratio": round(odds, 2) if np.isfinite(odds) else float("inf"),
            "concordance": round(concordance, 3),
            "direction": direction,
            "chip_best_qvalue": chip_q,
            "chip_best_fe": round(chip_fe, 2),
            "n_targets_de_up": n_up,
            "n_targets_de_down": n_down,
            "n_targets_de_total": n_de_t,
            "n_targets_in_background": len(targets_bg),
            "pct_targets_de": round(n_de_t / len(targets_bg), 4),
            "n_background": n_background,
            "source": source,
        })

    if not rows:
        print("  no TFs passed the minimum-overlap threshold")
        return pd.DataFrame()

    out = (pd.DataFrame(rows)
           .sort_values("regulatory_score", ascending=False)
           .reset_index(drop=True))
    n_act = int((out["direction"] == "activator").sum())
    n_rep = int((out["direction"] == "repressor").sum())
    n_mix = int((out["direction"] == "mixed").sum())
    print(f"  scored {len(out)} TFs ({n_act} activators, {n_rep} repressors, {n_mix} mixed)")
    return out
