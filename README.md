# DoubletProp

An R package for detecting isogenic doublets in single-cell RNA-seq data by
extending existing doublet calls to their nearest neighbors (NNs).

## Background

Genetic demultiplexing software (e.g., demuxlet) identifies *allogenic* doublets,
which are droplets containing cells from two different individuals.
However, doublets from the same individuals (*isogenic* doublets) are invisible to it.

`DoubletProp` flags droplets whose NNs are enriched for known doublets.
The threshold for flagging is, unless specified by user, automatically determined
based on the frequency of doublets and the proportion of individuals.

Although this software is designed and tested for genetically multiplexed libraries,
it will also work for libraries multiplexed with hashtag oligos.

## Installation

```r
remotes::install_github("masashi-CU/DoubletProp")
```

## Usage

```r
library(DoubletProp)

# Frequency of isogenic doubletes are automatically inferred from donor labels in singlets.
obj <- doublet_prop(
  object      = seurat_obj,
  p           = "auto",
  doublet_col = "DROPLET.TYPE",   # "SNG" / "DBL"
  donor_col   = "SNG.BEST.GUESS"  # donor IDs for singlets
)

table(seurat_obj$nn.doublet.prediction)
#   DBL    SNG isoDBL
#   312   4201     58

# Alternatively, a threshold for p-value in enrichment test can be specfied.
obj <- doublet_prop(
  object      = seurat_obj,
  p           = 0.01,
  doublet_col = "DROPLET.TYPE",   # "SNG" / "DBL"
)

```

## Key parameters

| Parameter | Default | Description |
|---|---|---|
| `object` | - | Preprocessed Seurat object with an existing doublet-call column |
| `p` | `"auto"` | P-value threshold of binomial enrichment test. `"auto"`: estimated from donor fraction. |
| `doublet_col` | `"DROPLET.TYPE"` | Metadata column of existing doublet calls |
| `singlet_value` | `"SNG"` | Value indicating a singlet in the doublet calls|
| `doublet_value` | `"DBL"` | Value indicating a known doublet in the doublet calls |
| `donor_col` | `"SNG.BEST.GUESS"` | Metadata column of donor IDs. labels for homotypic estimation |
| `graph.name` | `"pca_snn"` | Name of neighbor graph to use |

## Output columns

- **`nn.doublet.proportion`** — fraction of each cell's nearest neighbors that are known doublets
- **`nn.doublet.prediction`** — updated doublet calls. Newly predicted isogenic doublets have `isoDBL`.
  All the other cells remain the same value as the `doublet_call` column.

