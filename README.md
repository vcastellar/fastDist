# fastDist

Fast computation of pairwise distances, dissimilarities and similarities between the rows of two matrices.

`fdist()` dispatches to C++
backends built on [RcppArmadillo](https://cran.r-project.org/package=RcppArmadillo)
and parallelised with OpenMP where available. Unlike `stats::dist()` and
packages built around it, `fdist()` computes **cross distances** directly:
given `A` (`m x k`) and `B` (`n x k`), it returns the `m x n` matrix of
distances between every row of `A` and every row of `B`, with no stacking or
slicing tricks. When `B` is omitted, only the upper triangle of the symmetric
result is computed.

## Installation

fastDist requires R 4.1 or later.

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
fdist_methods()
fdist_methods(details = TRUE)  # include descriptions and similarity support
fsimil_methods()              # names accepted by fsimil()
fsimil_methods(details = TRUE) # similarity names and descriptions
```

## Distances and dissimilarities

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

fastDist had the lowest mean time in 33 of 33 cases with at least
one comparable package. The matrix benchmarks used 5,000 rows in A and 1,000,
5,000, or 10,000 rows in B, with 100 columns. Mixed-data Gower used 100, 500, or
1,000 rows per table and five columns. Each combination had five timed
repetitions. The run used R 4.5.3 on Debian 13, with four threads configured for
fastDist and parallelDist and one BLAS thread.

**Mean time in seconds with 10,000 rows in B**

| Method | fastDist | parallelDist | proxy | rdist |
|---|---:|---:|---:|---:|
| Euclidean | 2.46 | 13.66 | 26.70 | 5.01 |
| Manhattan | 2.19 | 10.79 | 28.30 | 4.82 |
| Minkowski | 2.80 | 11.02 | 32.51 | 4.66 |
| Canberra | 2.59 | — | — | 14.75 |
| Supremum | 2.22 | 11.75 | 24.77 | 4.51 |
| Hamming | 7.73 | — | — | — |
| Jaccard | 2.50 | 13.90 | 67.36 | 42.77 |
| Cosine similarity | 2.40 | — | 27.84 | — |
| Pearson similarity | 2.14 | — | 529.55 | — |
| Jaccard similarity | 2.62 | — | 64.10 | — |

A dash marks an excluded or unavailable comparison. The parallelDist timings
include stacking A and B, computing the square distance matrix, and extracting
the cross-distance block. For Euclidean distance at this size, peak resident
memory was about 845 MiB for fastDist, 3,909 MiB for parallelDist,
470 MiB for proxy, and 844 MiB for rdist.

For **mixed-data Gower** with 1,000 rows per table, the mean time across two
tables was 0.011 s for fastDist and 190.432 s for proxy. Within one
table, it was 0.007 s for fastDist and 0.046 s for cluster.

![Mean benchmark times by distance or similarity and input size](benchmark/results/timings.png)

The run measured 99 combinations across 495 repetitions. See the
[full report](benchmark/results/report.txt), [summary CSV](benchmark/results/summary.csv),
[per-repetition CPU and RAM data](benchmark/results/repetitions.csv),
[15 exclusions and their reasons](benchmark/results/exclusions.csv), and
[R session details](benchmark/results/session.txt).

To reproduce the run from the repository root:

```sh
Rscript benchmark/benchmark_comparison.R
```

The script saves its output in `benchmark-results/`. Install `callr`,
`microbenchmark`, and `ps` to run it. Install the optional comparison
packages and `ggplot2` for the PNG. Use `--quick` for a small run. The original
two-package comparison is in [benchmark_parallelDist.R](benchmark/benchmark_parallelDist.R).

## License

GPL-3
