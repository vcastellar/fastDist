# fastDist

Fast computation of pairwise distances between the rows of two matrices.

`fdist()` dispatches to C++
backends built on [RcppArmadillo](https://cran.r-project.org/package=RcppArmadillo)
and parallelised with OpenMP where available. Unlike `stats::dist()` and
packages built around it, `fdist()` computes **cross distances** directly:
given `A` (`m x k`) and `B` (`n x k`), it returns the `m x n` matrix of
distances between every row of `A` and every row of `B`, with no stacking or
slicing tricks. When `B` is omitted, only the upper triangle of the symmetric
result is computed.

## Installation

```r
# development version from GitHub
# install.packages("remotes")
remotes::install_github("vcastellar/fastDist")
```

## Usage

```r
library(fastDist)

set.seed(1)
A <- matrix(rnorm(1000 * 50), 1000, 50)
B <- matrix(rnorm( 500 * 50),  500, 50)

D <- fdist(A, B, method = "euclidean")   # 1000 x 500 cross distances
S <- fdist(A, method = "cosine")         # 1000 x 1000 symmetric matrix

# list all available methods
fdistregistry$get_entry_names()
```

## Supported distance methods

| method                    | intended data                       |
|---------------------------|-------------------------------------|
| `euclidean`               | general numeric                     |
| `manhattan`               | general numeric                     |
| `minkowski` (order `p`)   | general numeric                     |
| `supremum` (Chebyshev)    | general numeric                     |
| `squared_euclidean`       | general numeric (k-means, etc.)     |
| `standardized_euclidean`  | numeric, mixed units                |
| `correlation`             | profiles / expression data          |
| `cosine`                  | embeddings, text vectors            |
| `spearman`                | rank-based profiles                 |
| `canberra`                | non-negative, sparse counts         |
| `bray_curtis`             | abundances / compositional          |
| `hellinger`               | distributions                       |
| `chi_squared`             | histograms                          |
| `jensen_shannon`          | probability distributions           |
| `hamming`                 | binary / categorical codes          |
| `jaccard`                 | binary / sets                       |
| `gower`                   | mixed-scale numeric or mixed types  |
| `haversine`               | geographic (lat, lon) in degrees    |
| `mahalanobis`             | numeric, covariance-aware           |

See `?fdist` for the exact definition of each metric, and the vignette
(`vignette("fastDist")`) for a guided tour.

### Similarities and mixed data

`fsimil()` computes cosine, Pearson correlation, or Jaccard similarity
between rows of one or two matrices. Larger values indicate greater similarity.

```r
fsimil(A, B, method = "cosine")
```

For Gower distance, supply data frames to preserve numeric, categorical,
ordinal and binary columns. Logical columns are asymmetric by default,
so two `FALSE` values are skipped for that pair. Use `type` to specify
symmetric binary columns. When comparing two data frames, numeric and ordinal
ranges are estimated from both tables.

```r
survey <- data.frame(
  age = c(25, 40, 35),
  group = factor(c("red", "blue", "red")),
  active = c(FALSE, FALSE, TRUE)
)
fdist(survey, method = "gower", type = list(symm = "active"))
```

## Benchmarks

In this run, fastDist had the lowest mean time in all 18 cases where at least
one other package matched its results. The benchmark used 5,000 rows in A and
1,000, 5,000, or 10,000 rows in B, with 100 columns and five timed repetitions
per combination. The run used R 4.5.3 on Debian 13, with four threads configured
for fastDist and parallelDist and one BLAS thread.

**Mean time in seconds with 10,000 rows in B**

| Method | fastDist | parallelDist | proxy | rdist |
|---|---:|---:|---:|---:|
| Euclidean | 2.07 | 9.81 | 25.86 | 4.56 |
| Manhattan | 2.01 | 9.62 | 26.83 | 4.75 |
| Minkowski | 2.66 | 12.46 | 32.72 | 4.80 |
| Canberra | 3.35 | — | — | 14.88 |
| Supremum | 1.94 | 10.60 | 24.25 | 4.18 |
| Hamming | 7.84 | — | — | — |
| Jaccard | 2.24 | 12.92 | 65.63 | 42.21 |

A dash marks an excluded comparison. Hamming had no comparable result from
another package at any tested size. For Euclidean distance with 10,000 rows in
B, peak resident memory was about 844 MiB for fastDist, 3,909 MiB for
parallelDist, 470 MiB for proxy, and 844 MiB for rdist. The parallelDist timings
include stacking A and B, computing the square distance matrix, and extracting
the cross-distance block.

![Mean benchmark times across three input sizes, grouped by distance method](benchmark/results/timings.png)

The run measured 69 combinations across 345 repetitions. See the
[full report](benchmark/results/report.txt), [summary CSV](benchmark/results/summary.csv),
[per-repetition CPU and RAM data](benchmark/results/repetitions.csv),
[15 exclusions and their reasons](benchmark/results/exclusions.csv), and
[R session details](benchmark/results/session.txt).

To reproduce the run from the repository root:

```sh
Rscript benchmark/benchmark_comparison.R
```

The script saves its output in `benchmark-results/`. Use `--quick` for a small
check and install `ggplot2` to generate the PNG. The original two-package
comparison is available in [benchmark_parallelDist.R](benchmark/benchmark_parallelDist.R).

## License

GPL-3
