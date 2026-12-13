matrix_method <- function(fun, description) {
  force(fun)
  list(
    fun = function(A, B, p) fun(A, B),
    description = description
  )
}

.distance_methods <- list(
  euclidean = matrix_method(.euclidean, "Euclidean distance"),
  manhattan = matrix_method(.manhattan, "Manhattan distance"),
  minkowski = list(
    fun = function(A, B, p) .minkowski(A, B, if (is.null(p)) 2 else p),
    description = "Minkowski distance"
  ),
  correlation = matrix_method(.correlation, "correlation distance"),
  cosine = matrix_method(.cosine, "cosine distance"),
  canberra = matrix_method(.canberra, "Canberra distance"),
  supremum = matrix_method(.supremum, "supremum distance"),
  squared_euclidean = matrix_method(.squared_euclidean, "squared Euclidean distance"),
  bray_curtis = matrix_method(.braycurtis, "Bray-Curtis distance"),
  hellinger = matrix_method(.hellinger, "Hellinger distance"),
  chi_squared = matrix_method(.chisquared, "chi-squared distance"),
  jensen_shannon = matrix_method(.jensenshannon, "Jensen-Shannon distance"),
  haversine = matrix_method(.haversine, "Haversine (great-circle) distance"),
  standardized_euclidean = matrix_method(.standardized_euclidean, "standardized Euclidean distance"),
  spearman = matrix_method(.spearman, "Spearman correlation distance"),
  mahalanobis = list(
    fun = function(A, B, p) .mahalanobis(A),
    description = "Mahalanobis distance"
  ),
  hamming = matrix_method(.hamming, "Hamming distance"),
  jaccard = matrix_method(.jaccard, "Jaccard distance"),
  gower = matrix_method(.gower, "Gower distance")
)

#' List Available Distance Methods
#'
#' Lists the exact method names accepted by [fdist()].
#'
#' @param details A single logical value. Include descriptions if `TRUE`.
#' @return A character vector of method names, or a data frame with columns
#'   `method` and `description` when `details = TRUE`.
#' @examples
#' fdist_methods()
#' fdist_methods(details = TRUE)
#' @export
fdist_methods <- function(details = FALSE) {
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("details must be TRUE or FALSE.")
  }
  methods <- names(.distance_methods)
  if (!details) return(methods)
  data.frame(
    method = methods,
    description = vapply(.distance_methods, `[[`, character(1), "description"),
    row.names = NULL
  )
}
