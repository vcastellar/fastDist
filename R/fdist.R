#' Pairwise Distances Between Rows
#'
#' Computes distances between every row of `A` and every row of `B`, or between
#' all pairs of rows in `A` when `B` is omitted.
#'
#' @param A A numeric or logical matrix with observations in rows and
#'   features in columns, or an object that [base::as.matrix()] converts to
#'   such a matrix. Gower also accepts a data frame with mixed column types.
#' @param B A second input in the same format as `A`. Supply the same features
#'   in the same column order as in `A`. With `B = NULL` (the default),
#'   distances are computed within `A`. Mahalanobis always uses only `A`.
#' @param method A single, exact method name. See **Distance methods** below or
#'   call `fdistregistry$get_entry_names()` to list the registered methods.
#' @param p The order of the Minkowski distance. Supply a finite numeric
#'   scalar \eqn{p \ge 1} for the standard metric. If `NULL`, the value in
#'   [fdistregistry] is used (initially `2`). The built-in methods other than
#'   Minkowski ignore `p`.
#' @param type For Gower with data frames, an optional list with elements
#'   `symm` and/or `asymm`. Each element identifies binary columns by name
#'   or position. These columns must contain values coded as `0` and `1`
#'   or as logicals, with missing values allowed.
#' @param weights For Gower with data frames, a nonnegative finite weight per
#'   column, in column order. Supply one value to use it for all columns.
#'   At least one weight must be positive. The default gives all columns
#'   equal weight.
#'
#' @section Input requirements:
#' Supply finite data with at least one feature. Gower with data frames
#' handles missing values pairwise. For the other input or method combinations,
#' handle missing values (`NA` or `NaN`) before calling `fdist()`. Matrices are
#' compared by column position. Encode categorical values consistently as
#' numeric codes for Hamming distance.
#'
#' @section Parallel execution:
#' When built with OpenMP, fastDist uses up to two threads by default.
#' Set the `OMP_NUM_THREADS` environment variable before starting R to
#' control the number of threads.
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
#'   Gower distance. For matrices, it averages absolute numeric differences
#'   after scaling each feature by its range.
#'   \deqn{d(x_i, y_j) = \frac{1}{k}\sum_{c=1}^{k}\frac{|x_{ic}-y_{jc}|}{R_c},}
#'   where \eqn{R_c} is the range (max - min) of feature \eqn{c} in `A`.
#'   A zero range is replaced by `1`. Values in `B` outside the ranges of
#'   `A` can yield distances greater than `1`. Swapping `A` and `B` can
#'   change the ranges and the resulting distances. See **Gower for mixed
#'   data** for data frames.
#'   }
#' }
#'
#' @section Gower for mixed data:
#' Supply one data frame for within-table distances or two data frames with
#' the same unique column names in the same order for cross distances.
#' Corresponding columns must have compatible types. The distance is the
#' weighted mean of the following per-column dissimilarities:
#'
#' - Numeric columns contribute the absolute difference divided by the
#'   observed range across both inputs. Constant columns contribute zero.
#' - Unordered factors and character columns contribute zero for matching
#'   labels and one for different labels.
#' - Ordered factors use their level codes and are scaled by the observed
#'   range of those codes. When comparing two tables, both factors must have
#'   the same levels in the same order.
#' - Binary columns contribute zero for matching values and one for different
#'   values. Asymmetric binary columns omit pairs where both values are zero.
#'   Logical columns are asymmetric by default. Use `type = list(symm = ...)`
#'   or `type = list(asymm = ...)` to specify which binary convention to use.
#'
#' A column with a missing value in either row is omitted for that pair.
#' The result is `NA` for pairs with no comparable column of positive
#' weight. Within-table comparisons have a zero diagonal.
#'
#' @return A numeric matrix of size `nrow(A) x nrow(B)`, where entry
#'   `[i, j]` is the distance between row `i` of `A` and row `j` of `B`.
#'   If `B` is omitted, or the method is Mahalanobis, the result is a
#'   symmetric `nrow(A) x nrow(A)` matrix of distances within `A`. The
#'   diagonal follows the selected method's conventions for self-distances.
#'   Gower results from data frames use the input row names as dimnames.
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
#' # mixed types: numeric, nominal and symmetric binary columns
#' survey <- data.frame(
#'   age = c(25, 40, 35),
#'   group = factor(c("red", "blue", "red")),
#'   active = c(FALSE, FALSE, TRUE)
#' )
#' fdist(survey, method = "gower", type = list(symm = "active"))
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
#' @references
#' Deza, M. M. and Deza, E. (2016). *Encyclopedia of Distances*.
#' 4th edition, Springer. \doi{10.1007/978-3-662-52844-0}.
#'
#' Bray, J. R. and Curtis, J. T. (1957). An ordination of the upland forest
#' communities of southern Wisconsin. *Ecological Monographs*, 27(4),
#' 325-349. \doi{10.2307/1942268}.
#'
#' Endres, D. M. and Schindelin, J. E. (2003). A new metric for probability
#' distributions. *IEEE Transactions on Information Theory*, 49(7),
#' 1858-1860. \doi{10.1109/TIT.2003.813506}.
#'
#' Gower, J. C. (1971). A general coefficient of similarity and some of its
#' properties. *Biometrics*, 27(4), 857-871. \doi{10.2307/2528823}.
#'
#' Hamming, R. W. (1950). Error detecting and error correcting codes.
#' *Bell System Technical Journal*, 29(2), 147-160.
#' \doi{10.1002/j.1538-7305.1950.tb00463.x}.
#'
#' Jaccard, P. (1912). The distribution of the flora in the Alpine zone.
#' *New Phytologist*, 11(2), 37-50. \doi{10.1111/j.1469-8137.1912.tb05611.x}.
#'
#' Kaufman, L. and Rousseeuw, P. J. (1990). *Finding Groups in Data:
#' An Introduction to Cluster Analysis*. Wiley. \doi{10.1002/9780470316801}.
#'
#' Legendre, P. and Gallagher, E. D. (2001). Ecologically meaningful
#' transformations for ordination of species data. *Oecologia*, 129, 271-280.
#' \doi{10.1007/s004420100716}.
#'
#' Lin, J. (1991). Divergence measures based on the Shannon entropy.
#' *IEEE Transactions on Information Theory*, 37(1), 145-151. \doi{10.1109/18.61115}.
#'
#' Mahalanobis, P. C. (1936). On the generalised distance in statistics.
#' *Proceedings of the National Institute of Sciences of India*, 2(1), 49-55.
#'
#' Pearson, K. (1896). Mathematical contributions to the theory of evolution.
#' III. Regression, heredity, and panmixia. *Philosophical Transactions of
#' the Royal Society of London. Series A*, 187, 253-318.
#' \doi{10.1098/rsta.1896.0007}.
#'
#' Sinnott, R. W. (1984). Virtues of the haversine.
#' *Sky & Telescope*, 68(2), 159.
#'
#' Spearman, C. (1904). The proof and measurement of association between
#' two things. *The American Journal of Psychology*, 15(1), 72-101.
#' \doi{10.2307/1412159}.
#'
#' @seealso [fsimil()] for similarities, and [fdistregistry] for the
#'   registry of available distance backends.
#' @export
fdist <- function(A, B = NULL, method, p = NULL, type = list(), weights = NULL) {
  if (!method %in% fdistregistry$get_entry_names()) {
    stop(paste(method, "not found in fdistregistry"))
  }
  if (method == "gower" && is.data.frame(A) && (is.null(B) || is.data.frame(B))) {
    return(gower_data_frame(A, B, type, weights))
  }
  if (!identical(type, list()) || !is.null(weights)) {
    stop("type and weights are only supported for Gower distance between data frames.")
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
