#' Pairwise Distances Between Rows
#'
#' Computes distances between every row of `A` and every row of `B`, or between
#' all pairs of rows in `A` when `B` is omitted.
#'
#' @param A A numeric or logical matrix with observations in rows and
#'   features in columns, or an object that [base::as.matrix()] converts to such
#'   a matrix.
#' @param B A second input in the same format as `A`. Supply the same features
#'   in the same column order as in `A`. With `B = NULL` (the default),
#'   distances are computed within `A`. Mahalanobis always uses only `A`.
#' @param method A single, exact method name. See **Distance methods** below or
#'   call `fdistregistry$get_entry_names()` to list the registered methods.
#' @param p The order of the Minkowski distance. Supply a finite numeric
#'   scalar \eqn{p \ge 1} for the standard metric. If `NULL`, the value in
#'   [fdistregistry] is used (initially `2`). The built-in methods other than
#'   Minkowski ignore `p`.
#'
#' @section Input requirements:
#' Supply complete, finite data with at least one feature. Handle missing
#' values (`NA` or `NaN`) and infinities before calling `fdist()`. The
#' matrices are compared by column position. Encode categorical values
#' consistently as numeric codes for Hamming distance.
#'
#' @section Distance methods:
#' Let \eqn{x_i = (x_{i1}, \ldots, x_{ik})} be row `i` from `A` and
#' \eqn{y_j = (y_{j1}, \ldots, y_{jk})} be row `j` from `B` (from `A` if
#' `B` is omitted).
#'
#' \describe{
#'   \item{`"euclidean"`}{
#'   Standard \eqn{L_2} distance.
#'   \deqn{d(x_i, y_j) = \sqrt{\sum_{c=1}^{k} (x_{ic} - y_{jc})^2}.}
#'   }
#'
#'   \item{`"manhattan"`}{
#'   City-block (\eqn{L_1}) distance.
#'   \deqn{d(x_i, y_j) = \sum_{c=1}^{k} |x_{ic} - y_{jc}|.}
#'   }
#'
#'   \item{`"minkowski"`}{
#'   Generalized \eqn{L_p} distance controlled by `p`.
#'   \deqn{d(x_i, y_j) = \left(\sum_{c=1}^{k} |x_{ic} - y_{jc}|^p\right)^{1/p}.}
#'   Special cases: `p = 1` gives Manhattan and `p = 2` gives Euclidean.
#'   }
#'
#'   \item{`"correlation"`}{
#'   Correlation distance, defined as one minus the Pearson correlation between
#'   centered row vectors.
#'   \deqn{d(x_i, y_j) = 1 - \frac{\sum_{c=1}^{k}(x_{ic}-\bar{x}_i)(y_{jc}-\bar{y}_j)}
#'   {\sqrt{\sum_{c=1}^{k}(x_{ic}-\bar{x}_i)^2}\sqrt{\sum_{c=1}^{k}(y_{jc}-\bar{y}_j)^2}}.}
#'   If either row is constant, the distance is `1`, including a constant
#'   row compared with itself.
#'   }
#'
#'   \item{`"cosine"`}{
#'   Cosine distance, defined as one minus cosine similarity.
#'   \deqn{d(x_i, y_j) = 1 - \frac{\sum_{c=1}^{k}x_{ic}y_{jc}}
#'   {\sqrt{\sum_{c=1}^{k}x_{ic}^2}\sqrt{\sum_{c=1}^{k}y_{jc}^2}}.}
#'   If either row is all zero, the distance is `1`, including two all-zero
#'   rows.
#'   }
#'
#'   \item{`"canberra"`}{
#'   Canberra distance (feature-wise normalized absolute differences).
#'   \deqn{d(x_i, y_j) = \sum_{c=1}^{k}\frac{|x_{ic}-y_{jc}|}{|x_{ic}|+|y_{jc}|},}
#'   where terms with zero denominator contribute `0`.
#'   }
#'
#'   \item{`"supremum"`}{
#'   Supremum (Chebyshev, \eqn{L_\infty}) distance.
#'   \deqn{d(x_i, y_j) = \max_{c=1,\ldots,k}|x_{ic}-y_{jc}|.}
#'   }
#'
#'   \item{`"squared_euclidean"`}{
#'   Squared Euclidean distance (Euclidean without the final square root),
#'   useful for clustering algorithms such as k-means.
#'   \deqn{d(x_i, y_j) = \sum_{c=1}^{k} (x_{ic} - y_{jc})^2.}
#'   }
#'
#'   \item{`"bray_curtis"`}{
#'   Bray-Curtis dissimilarity for non-negative data such as abundances.
#'   \deqn{d(x_i, y_j) = \frac{\sum_{c=1}^{k}|x_{ic}-y_{jc}|}
#'   {\sum_{c=1}^{k}|x_{ic}+y_{jc}|},}
#'   where a zero denominator yields `0`.
#'   }
#'
#'   \item{`"hellinger"`}{
#'   Hellinger distance between non-negative vectors. To compare probability
#'   distributions, supply rows that already sum to one.
#'   \deqn{d(x_i, y_j) = \frac{1}{\sqrt{2}}
#'   \sqrt{\sum_{c=1}^{k}(\sqrt{x_{ic}}-\sqrt{y_{jc}})^2}.}
#'   }
#'
#'   \item{`"chi_squared"`}{
#'   Symmetric chi-squared distance for non-negative data such as histograms.
#'   \deqn{d(x_i, y_j) = \frac{1}{2}\sum_{c=1}^{k}
#'   \frac{(x_{ic}-y_{jc})^2}{x_{ic}+y_{jc}},}
#'   where terms with zero denominator contribute `0`.
#'   }
#'
#'   \item{`"jensen_shannon"`}{
#'   Jensen-Shannon distance (square root of the Jensen-Shannon divergence,
#'   natural logarithm) for non-negative data. Rows with a positive sum are
#'   normalized to sum to one, and all-zero rows are kept as zero vectors.
#'   With these normalized inputs and \eqn{m = (x_i + y_j)/2},
#'   \deqn{d(x_i, y_j) = \sqrt{\tfrac{1}{2}\!\sum_c x_{ic}\log\frac{x_{ic}}{m_c}
#'   + \tfrac{1}{2}\!\sum_c y_{jc}\log\frac{y_{jc}}{m_c}}.}
#'   Terms with zero weight contribute `0`. Two all-zero rows have distance
#'   `0`, and an all-zero row paired with a positive-sum row has distance
#'   \eqn{\sqrt{\log(2)/2}}.
#'   }
#'
#'   \item{`"haversine"`}{
#'   Great-circle distance in kilometres between points given as
#'   `(latitude, longitude)` in degrees. Supply exactly two columns in that
#'   order. With latitudes \eqn{\phi_i, \phi_j} and coordinate differences
#'   \eqn{\Delta\phi, \Delta\lambda} converted to radians,
#'   \deqn{a = \sin^2(\Delta\phi / 2)
#'   + \cos(\phi_i)\cos(\phi_j)\sin^2(\Delta\lambda / 2),\quad
#'   d(x_i, y_j) = 2 R \arcsin(\sqrt{a}),}
#'   where \eqn{R = 6371} km.
#'   }
#'
#'   \item{`"standardized_euclidean"`}{
#'   Euclidean distance with squared differences weighted by the inverse of
#'   the corresponding sample variance \eqn{s_c^2} estimated from `A`.
#'   \deqn{d(x_i, y_j) = \sqrt{\sum_{c=1}^{k}\frac{(x_{ic}-y_{jc})^2}{s_c^2}},}
#'   where features with zero variance in `A` contribute `0`, even when
#'   their values in `B` differ. Swapping `A` and `B` can change the
#'   variances and the resulting distances.
#'   }
#'
#'   \item{`"spearman"`}{
#'   Spearman correlation distance, i.e. one minus Spearman's rank correlation
#'   computed between the ranks within each row. Ties are assigned average ranks.
#'   \deqn{d(x_i, y_j) = 1 - \rho_s(x_i, y_j).}
#'   If either row is constant, the distance is `1`.
#'   }
#'
#'   \item{`"mahalanobis"`}{
#'   Mahalanobis distance using the sample covariance matrix \eqn{S} estimated
#'   from `A` (\eqn{B} is ignored).
#'   \deqn{d(x_i, x_j) = \sqrt{(x_i - x_j)^\top S^{-1}(x_i - x_j)}.}
#'   A well-defined Mahalanobis distance requires a positive-definite
#'   covariance matrix. Constant or collinear columns can make the inversion
#'   fail.
#'   }
#'
#'   \item{`"hamming"`}{
#'   Hamming distance, the count of positions where values differ by exact
#'   comparison. Use binary values or consistently coded numeric categories.
#'   \deqn{d(x_i, y_j) = \sum_{c=1}^{k} \mathbb{1}(x_{ic} \neq y_{jc}).}
#'   }
#'
#'   \item{`"jaccard"`}{
#'   Jaccard distance for binary/set-based data (treating non-zero values as 1).
#'   \deqn{d(x_i, y_j) = 1 - \frac{|x_i \cap y_j|}{|x_i \cup y_j|},}
#'   where intersection and union are computed over the column positions with
#'   nonzero values. Two all-zero rows have distance `0`.
#'   }
#'
#'   \item{`"gower"`}{
#'   Gower distance for numeric features on different scales. It averages
#'   absolute numeric differences after scaling each feature by its range.
#'   \deqn{d(x_i, y_j) = \frac{1}{k}\sum_{c=1}^{k}\frac{|x_{ic}-y_{jc}|}{R_c},}
#'   where \eqn{R_c} is the range (max - min) of feature \eqn{c} in `A`.
#'   A zero range is replaced by `1`. Values in `B` outside the ranges of
#'   `A` can yield distances greater than `1`. Swapping `A` and `B` can
#'   change the ranges and the resulting distances.
#'   }
#' }
#'
#' @return A numeric matrix of size `nrow(A) x nrow(B)`, where entry
#'   `[i, j]` is the distance between row `i` of `A` and row `j` of `B`.
#'   If `B` is omitted, or the method is Mahalanobis, the result is a
#'   symmetric `nrow(A) x nrow(A)` matrix of distances within `A`. The
#'   diagonal follows the selected method's conventions for self-distances.
#'
#' @examples
#' set.seed(1)
#' A <- matrix(rnorm(5 * 3), nrow = 5, ncol = 3)
#' B <- matrix(rnorm(4 * 3), nrow = 4, ncol = 3)
#'
#' # cross distances between the rows of A and the rows of B
#' fdist(A, B, method = "euclidean")
#'
#' # distances within the rows of A (symmetric, zero diagonal)
#' fdist(A, method = "manhattan")
#'
#' # Minkowski distance of order p = 3
#' fdist(A, B, method = "minkowski", p = 3)
#'
#' # binary data: Hamming and Jaccard distances
#' X <- matrix(rbinom(5 * 8, 1, 0.5), nrow = 5, ncol = 8)
#' fdist(X, method = "hamming")
#' fdist(X, method = "jaccard")
#'
#' # mixed-scale numeric data: Gower distance
#' fdist(A, method = "gower")
#'
#' # non-negative weights: Jensen-Shannon normalizes the rows
#' counts <- rbind(c(3, 1, 0), c(0, 1, 3))
#' fdist(counts, method = "jensen_shannon")
#'
#' # geographic coordinates (latitude, longitude) in degrees
#' cities <- rbind(c(40.4168, -3.7038),  # Madrid
#'                 c(41.3851,  2.1734),  # Barcelona
#'                 c(48.8566,  2.3522))  # Paris
#' fdist(cities, method = "haversine")
#'
#' # all available methods
#' fdistregistry$get_entry_names()
#'
#' @seealso [fdistregistry] for the registry of available distance backends.
#' @export
fdist <- function(A, B = NULL, method, p = NULL) {
  if (!method %in% fdistregistry$get_entry_names()) {
    stop(paste(method, "not found in fdistregistry"))
  }
  A <- as.matrix(A)
  entry <- fdistregistry$get_entry(method)
  if (method == "mahalanobis") {
    result <- entry$fun(A)
  } else {
    if (is.null(B)) {
      B <- A
    } else {
      B <- as.matrix(B)
    }
    if (is.na(entry$p)) {
      result <- entry$fun(A, B)
    } else {
      if (is.null(p)) {
        p <- entry$p
      }
      result <- entry$fun(A, B, p)
    }
  }

  result
}
