# fastDist 1.1.0

## New features

* New distance methods: `"hamming"` (categorical/binary data), `"jaccard"`
  (binary/set data) and `"gower"` (range-scaled mixed data), bringing the
  total to 19 metrics.
* Gower accepts data frames with numeric, nominal, ordinal and binary
  columns, with optional weights and pairwise handling of missing values.
* `fsimil()` computes cosine, Pearson correlation and Jaccard similarities.
* `fdist(method = "minkowski")` no longer requires `p`: it defaults to the
  value stored in the registry (`p = 2`).
* New vignette *"Computing pairwise distances with fastDist"* covering all
  metrics, grouped by the kind of data they are intended for.
* New reproducible benchmark script `benchmark/benchmark_comparison.R`
  (package sources only) comparing `fdist()` with `parallelDist::parDist()`,
  `proxy::dist()` and `rdist::cdist()`, with a correctness check before
  timing.

## Bug fixes and internal changes

* `registry` is declared in `Imports`, with its functions imported in the
  package namespace. `LinkingTo` lists `Rcpp` and `RcppArmadillo`.
* `src/Makevars` and `src/Makevars.win` cleaned up: removed the unused
  `RcppParallel` linkage and the obsolete `CXX_STD = CXX11` setting; OpenMP
  is enabled through the standard `$(SHLIB_OPENMP_CXXFLAGS)` mechanism.
* `NAMESPACE` now exports `fdist()` and `fdistregistry` explicitly.
* `fdistregistry` is documented and `fdist()` gained runnable examples.
* Matrix backends validate feature counts before accessing the input buffers.
* OpenMP defaults to at most two threads. Set `OMP_NUM_THREADS` before
  starting R to select a different limit.
* The minimum R version is 4.1.0.

# fastDist 1.0

* First public version with the methods: Euclidean, Manhattan, Minkowski,
  correlation, cosine, Canberra, supremum, squared Euclidean, Bray-Curtis,
  Hellinger, chi-squared, Jensen-Shannon, Haversine, standardized Euclidean,
  Spearman and Mahalanobis.
