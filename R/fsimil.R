#' Pairwise Similarities Between Rows
#'
#' Computes cosine, Pearson correlation, or Jaccard similarity between rows.
#' Larger values indicate greater similarity. The result is one minus the
#' corresponding [fdist()] result.
#'
#' @param A A numeric or logical matrix with observations in rows and
#'   features in columns, or an object coercible to such a matrix. Supply
#'   complete, finite data.
#' @param B An optional second input with the same features in the same column
#'   order. With `B = NULL`, similarities are computed within `A`.
#' @param method A single method name, one of `"cosine"`, `"correlation"`, or
#'   `"jaccard"`.
#'
#' @details
#' Cosine similarity and Pearson correlation range from `-1` to `1`. Cosine
#' similarity is `0` if either row is all zero. Pearson correlation is
#' defined here as `0` if either row is constant. Jaccard similarity ranges
#' from `0` to `1`, uses nonzero entries as set membership, and is `1` for two
#' empty sets.
#'
#' @return A numeric matrix with one row per row of `A` and one column per
#'   row of `B`. If `B` is omitted, the matrix contains similarities
#'   between rows of `A`.
#'
#' @examples
#' A <- rbind(c(1, 0), c(0, 1), c(-1, 0))
#' fsimil(A, method = "cosine")
#' fsimil(A, matrix(c(1, 1), nrow = 1), method = "jaccard")
#'
#' @references
#' Deza, M. M. and Deza, E. (2016). *Encyclopedia of Distances*.
#' 4th edition, Springer. \doi{10.1007/978-3-662-52844-0}.
#'
#' Jaccard, P. (1912). The distribution of the flora in the Alpine zone.
#' *New Phytologist*, 11(2), 37-50. \doi{10.1111/j.1469-8137.1912.tb05611.x}.
#'
#' Pearson, K. (1896). Mathematical contributions to the theory of evolution.
#' III. Regression, heredity, and panmixia. *Philosophical Transactions of
#' the Royal Society of London. Series A*, 187, 253-318.
#' \doi{10.1098/rsta.1896.0007}.
#'
#' @seealso [fdist()] for distances and dissimilarities, [fsimil_methods()] for supported names.
#' @export
fsimil <- function(A, B = NULL, method) {
  if (!is.character(method) || length(method) != 1L ||
      !method %in% fsimil_methods()) {
    stop("method must be one of the names returned by fsimil_methods().")
  }
  1 - fdist(A, B, method = method)
}
