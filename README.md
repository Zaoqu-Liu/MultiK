# MultiK <img src="man/figures/logo.png" align="right" height="139" />

<!-- badges: start -->
[![R-universe](https://zaoqu-liu.r-universe.dev/badges/MultiK)](https://zaoqu-liu.r-universe.dev/MultiK)
[![CRAN status](https://www.r-pkg.org/badges/version/MultiK)](https://CRAN.R-project.org/package=MultiK)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

## Overview

**MultiK** is a computational framework for objective determination of optimal cluster numbers in single-cell RNA sequencing (scRNA-seq) data. The method addresses a fundamental challenge in unsupervised clustering: selecting the appropriate number of clusters (K) without prior biological knowledge.

The algorithm employs a **subsampling-based consensus clustering** approach combined with the **Proportion of Ambiguous Clustering (PAC)** metric to evaluate clustering stability across multiple resolution parameters. Statistical validation of cluster separability is performed using **SigClust** (Liu et al., 2008), a hypothesis testing framework for assessing significance of clustering results.

## Methodology

### Algorithm Overview

1. **Subsampling**: Repeatedly subsample a fraction (default 80%) of cells
2. **Multi-resolution Clustering**: Apply Seurat clustering across a range of resolution parameters (0.05–2.0)
3. **Consensus Matrix Construction**: For each K, compute the consensus matrix representing co-clustering frequency
4. **Stability Assessment**: Calculate PAC and relative PAC (rPAC) to quantify clustering ambiguity
5. **Optimal K Selection**: Identify K values on the Pareto frontier of stability and frequency
6. **Statistical Validation**: Perform pairwise SigClust tests to validate cluster separability

### Key Features

- **Objective K Selection**: Data-driven approach without arbitrary thresholds
- **Robustness Assessment**: Consensus clustering reveals stable vs. ambiguous cluster boundaries
- **Statistical Rigor**: SigClust provides p-values for cluster separability
- **Scalability**: Parallel processing support for large datasets
- **Compatibility**: Works with Seurat v4 and v5

## Installation

### From R-universe (Recommended)

```r
install.packages("MultiK", repos = "https://zaoqu-liu.r-universe.dev")
```

### From GitHub

```r
# install.packages("remotes")
remotes::install_github("Zaoqu-Liu/MultiK")
```

### Dependencies

```r
# Required
install.packages(c("Seurat", "sigclust", "future", "future.apply"))

# Visualization
install.packages(c("ggplot2", "cowplot", "ggrepel", "gridExtra", "scales"))
```

## Quick Start

```r
library(MultiK)

# Load example data (3 cell line mixture)
data(p3cl)

# Step 1: Run MultiK algorithm
result <- MultiK(p3cl, reps = 100, cores = 4, seed = 42)

# Step 2: Visualize diagnostic plots
DiagMultiKPlot(result$k, result$consensus)

# Step 3: Extract clusters at optimal K
clusters <- getClusters(p3cl, optK = 3)

# Step 4: Statistical validation
pval <- CalcSigClust(p3cl, clusters$clusters[, 1], cores = 4)

# Step 5: Visualize results
PlotSigClust(p3cl, clusters$clusters[, 1], pval)
```

## Main Functions

| Function | Description |
|----------|-------------|
| `MultiK()` | Core consensus clustering algorithm |
| `DiagMultiKPlot()` | Generate diagnostic plots for K selection |
| `getClusters()` | Extract cluster assignments at specified K |
| `CalcSigClust()` | Pairwise SigClust significance testing |
| `PlotSigClust()` | Visualize SigClust results with dendrogram |

## Parameters

### MultiK()

| Parameter | Default | Description |
|-----------|---------|-------------|
| `reps` | 100 | Number of subsampling iterations |
| `pSample` | 0.8 | Proportion of cells to subsample |
| `resolution` | seq(0.05, 2, 0.05) | Resolution parameter range |
| `nPC` | 30 | Number of principal components |
| `k.param` | 20 | K-nearest neighbors for graph |
| `nfeatures` | 2000 | Number of variable features |
| `cores` | 1 | Parallel processing cores |
| `seed` | NULL | Random seed for reproducibility |

## Output Interpretation

### Diagnostic Plots

1. **Frequency Plot**: Higher frequency indicates K is consistently identified across resolutions
2. **rPAC Plot**: Lower rPAC indicates more stable clustering (less ambiguity)
3. **Trade-off Plot**: Optimal K lies on the Pareto frontier (high frequency + high stability)

### SigClust Results

- **Filled circles**: Statistically significant cluster separation (p < 0.05)
- **Open circles**: Non-significant separation (potential subclasses)

## Example Dataset

The package includes `p3cl`, a Seurat object containing ~2,600 cells from a three cell line mixture (Dong et al., 2019). This dataset serves as a benchmark with known ground truth.

```r
data(p3cl)
p3cl
```

## Parallel Processing

For large datasets, enable parallel processing:

```r
# Use 4 cores
result <- MultiK(seu, reps = 100, cores = 4)

# Auto-detect cores
result <- MultiK(seu, reps = 100, cores = NULL)
```

## Citation

If you use MultiK in your research, please cite:

> Liu Z, Liu S. MultiK: Objective selection of optimal cluster numbers in single-cell RNA sequencing data. *Bioinformatics* (2026).

## References

- Liu Y, Hayes DN, Nobel A, Marron JS. Statistical significance of clustering for high-dimension, low-sample size data. *J Am Stat Assoc.* 2008;103(483):1281-1293.
- Dong B, et al. Single-cell analysis supports a luminal-neuroendocrine transdifferentiation in human prostate cancer. *Commun Biol.* 2020;3:778.
- Șenbabaoğlu Y, et al. Critical limitations of consensus clustering in class discovery. *Sci Rep.* 2014;4:6207.

## License

MIT License © 2021-2026 Siyao Liu, Zaoqu Liu

## Contact

**Maintainer**: Zaoqu Liu

- Email: <liuzaoqu@163.com>
- ORCID: [0000-0002-0452-742X](https://orcid.org/0000-0002-0452-742X)
- GitHub: [https://github.com/Zaoqu-Liu](https://github.com/Zaoqu-Liu)

**Original Author**: Siyao Liu (<siyao@email.unc.edu>)

## Issues

Please report bugs and feature requests at [GitHub Issues](https://github.com/Zaoqu-Liu/MultiK/issues).
