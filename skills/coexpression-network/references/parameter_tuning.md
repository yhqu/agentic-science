# WGCNA Parameter Tuning

The defaults work for most well-behaved RNA-seq datasets, but every parameter has a
sensible reason to move. This document walks the levers, their interactions, and
common scenarios with concrete settings.

---

## Parameter Catalog

| Stage | Parameter | Default | What it controls | Tune-frequency |
|---|---|---|---|---|
| Filtering | `top_n_genes` | 5000 | Genes entering the network | High |
| Network | `power` | auto | Strength of connections | Critical |
| Network | `networkType` | "signed" | Whether negative correlations count | Medium |
| Network | `corType` | "pearson" | Robustness to outliers | Medium |
| Modules | `minModuleSize` | 30 | Smallest module allowed | High |
| Modules | `deepSplit` | 2 | Module-splitting aggressiveness | Medium |
| Modules | `mergeCutHeight` | 0.25 | Merge threshold for similar modules | High |

---

## `top_n_genes`

| Sample size | Conservative | Default | Aggressive |
|---|---|---|---|
| <30 | 3000 | 5000 | 7000 |
| 30–50 | 5000 | 8000 | 10000 |
| 50+ | 8000 | 10000 | 15000 |

Decrease when: small sample, exploratory pilot, poor data quality, computational constraint.

Increase when: large panel, comprehensive analysis, heterogeneous samples, high-quality data.

Diagnostic sweep:

```r
for (n in c(3000, 5000, 8000, 10000)) {
  data <- prepare_wgcna_data(expr_file, meta_file, top_n_genes = n)
  pwr  <- pick_soft_power(data$datExpr)
  cat("genes=", n, "  best R²=", max(pwr$sft$fitIndices[,2]), "\n")
}
```

Pick the largest n that still achieves R² ≥ 0.85 without runaway power.

---

## `power`

**Selection rule**: smallest power where R² ≥ 0.85; fallback to max-R² power if none reach.

| Data | Typical |
|---|---|
| RNA-seq | 6–12 |
| Microarray | 4–10 |
| High-noise | 12–20 |

Override scenarios:

- **Auto-selected power < 4**: too many connections, scale-free not achieved. Bump up manually to 6+.
- **Auto-selected power > 15**: data probably not scale-free. Check normalization, batch effects, gene filter, network type before forcing.

Trade-off: low power = denser, less selective network; high power = sparser, more selective; sweet spot = scale-free with reasonable mean connectivity (left and right plot from `pickSoftThreshold` together).

---

## `networkType`

| Option | What it does | When to use |
|---|---|---|
| `"signed"` | Adjacency = `((1+cor)/2)^power` — positives only | **Default**; biological networks are typically signed |
| `"unsigned"` | Adjacency = `|cor|^power` — both signs treated equally | Legacy microarray data; rare otherwise |
| `"signed hybrid"` | Negative correlations counted but reduced | Specific edge cases |

Signed is biologically more honest: gene A activating gene B (positive correlation) and gene A repressing gene B (negative) are different relationships and should not be summed by modulus.

---

## `corType`

| Option | Robustness | Speed | When |
|---|---|---|---|
| `"pearson"` | Default; OK if data is clean | Fast | Standard |
| `"bicor"` | Biweight midcorrelation — robust to outliers | Slower | Heterogeneous samples, possible outlier genes/samples |

Switch to bicor when there are obvious outliers you cannot remove (e.g. one sample with extreme expression in a few genes, but otherwise the run is fine).

---

## `minModuleSize`

| Use case | Setting |
|---|---|
| Broad biological themes | 50–100 |
| Standard | 30 |
| Focused gene set, want small modules | 20–25 |

If too many genes land in the grey (unassigned) module: try lowering to 25.

If you get many small, overlapping modules: raise to 50.

---

## `deepSplit`

0–4 integer. Higher = more aggressive splitting.

| Value | Effect |
|---|---|
| 0–1 | Large modules; broad themes |
| 2 default | Balanced |
| 3 | Small-medium; specific pathways |
| 4 | Maximum splitting; many small modules |

Interacts with `minModuleSize`: high deepSplit + low minModuleSize → many small modules; low deepSplit + high minModuleSize → few large modules.

---

## `mergeCutHeight`

Modules with eigengene correlation > (1 − mergeCutHeight) collapse into one.

| Value | Merge threshold | Effect |
|---|---|---|
| 0.10 | corr > 0.90 | Very aggressive |
| 0.15 | corr > 0.85 | Aggressive |
| 0.25 default | corr > 0.75 | Balanced |
| 0.35 | corr > 0.65 | Conservative |
| 0.50 | corr > 0.50 | Minimal merging |

Decrease when too many redundant, highly-correlated modules. Increase when modules keep collapsing into one giant module.

---

## Strategies

### Start with defaults

Run once with the defaults. Inspect:

1. Soft-power R² ≥ 0.85?
2. Number of modules (target 5–25)
3. Grey-module fraction (target <30%)
4. At least some module-trait correlations significant?

Tune one parameter at a time based on which check failed.

### Parameter sweep

When uncertain, sweep a small grid:

```r
grid <- expand.grid(
  top_n_genes      = c(3000, 5000, 8000),
  minModuleSize    = c(20, 30, 50),
  mergeCutHeight   = c(0.15, 0.25, 0.35)
)
results <- lapply(seq_len(nrow(grid)), function(i) {
  data <- prepare_wgcna_data(expr, meta, top_n_genes = grid$top_n_genes[i])
  pwr  <- pick_soft_power(data$datExpr)$power
  net  <- build_network(data$datExpr, power = pwr,
                        min_module_size = grid$minModuleSize[i],
                        merge_cut_height = grid$mergeCutHeight[i])
  list(grid[i, ], n_modules = length(unique(net$module_colors)) - 1,
       grey_frac = mean(net$module_colors == "grey"))
})
```

Pick the configuration with reasonable module count (5–25), low grey fraction (<30%), and good R² fit.

### Biology-validated tuning

Run with several settings, do enrichment on each, and pick the parameter set yielding the most coherent biological themes per module. Slow but trustworthy.

---

## Worked Scenarios

### Standard bulk RNA-seq, n=40

```r
top_n_genes      <- 5000
power            <- auto                 # typically 8–12
networkType      <- "signed"
minModuleSize    <- 30
deepSplit        <- 2
mergeCutHeight   <- 0.25
```

Defaults across the board. Inspect R², module sizes, trait correlations.

### Small dataset, n=20

```r
top_n_genes      <- 3000
power            <- auto                 # often low (4–8)
networkType      <- "signed"
minModuleSize    <- 25
deepSplit        <- 2
mergeCutHeight   <- 0.30
```

Conservative throughout; validate findings on an independent cohort if at all possible.

### Large dataset, n>100

```r
top_n_genes      <- 10000
power            <- auto                 # typically 10–14
networkType      <- "signed"
minModuleSize    <- 50
deepSplit        <- 2
mergeCutHeight   <- 0.20
```

You can support more genes and finer modules; merging is more aggressive because you have the power to separate them.

### Heterogeneous samples (multi-tissue)

```r
top_n_genes      <- 8000
corType          <- "bicor"
networkType      <- "signed"
minModuleSize    <- 40
deepSplit        <- 1
mergeCutHeight   <- 0.20
```

bicor handles outlier genes; lower deepSplit + higher merging biases toward conserved modules across tissues. Consider per-tissue WGCNA + module-preservation analysis as an alternative.

### Focused gene set (<1000 DE genes)

```r
top_n_genes      <- all_genes
power            <- auto                 # may need higher
networkType      <- "signed"
minModuleSize    <- 15
deepSplit        <- 3
mergeCutHeight   <- 0.30
```

Below 1000 genes WGCNA gets shaky — consider direct correlation networks instead.

### Poor scale-free fit (R² < 0.70)

1. Reduce top_n_genes to 3000
2. Switch to `corType="bicor"`
3. Check / correct batch effects with ComBat
4. As a last resort, accept the highest available R² and document it

---

## Reference Table

| To achieve … | Adjust … | Direction |
|---|---|---|
| Better scale-free fit | `top_n_genes` | Decrease |
| Fewer modules | `minModuleSize` | Increase |
| Fewer modules | `mergeCutHeight` | Decrease |
| More modules | `deepSplit` | Increase |
| Larger modules | `minModuleSize` | Increase |
| Larger modules | `deepSplit` | Decrease |
| Fewer grey genes | `minModuleSize` | Decrease |
| Robust to outliers | `corType` | "bicor" |
