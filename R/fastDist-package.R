#' fastDist: Pairwise Distances and Similarities Between Rows
#'
#' Use [fdist()] to compute distances within a matrix or between two matrices.
#' The Gower method also accepts data frames with mixed column types. Use
#' [fsimil()] for cosine, Pearson correlation, and Jaccard similarity.
#'
#' @references
#' Eddelbuettel, D. and Sanderson, C. (2014). RcppArmadillo: Accelerating R
#' with high-performance C++ linear algebra. *Computational Statistics &
#' Data Analysis*, 71, 1054-1063. \doi{10.1016/j.csda.2013.02.005}.
#'
#' @keywords internal
#' @useDynLib fastDist, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
