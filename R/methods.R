matrix_method <- function(fun, description, similarity_description = NA_character_) {
  force(fun)
  list(
    fun = function(A, B, p) fun(A, B),
    description = description,
    similarity_description = similarity_description
  )
}

.distance_methods <- list(
  euclidean = matrix_method(.euclidean, "Euclidean distance"),
  manhattan = matrix_method(.manhattan, "Manhattan distance"),
  minkowski = list(
    fun = function(A, B, p) .minkowski(A, B, if (is.null(p)) 2 else p),
    description = "Minkowski distance",
    similarity_description = NA_character_
  ),
  correlation = matrix_method(.correlation, "correlation distance",
    similarity_description = "Pearson correlation coefficient"),
  cosine = matrix_method(.cosine, "cosine distance",
    similarity_description = "Cosine similarity"),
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
    description = "Mahalanobis distance",
    similarity_description = NA_character_
  ),
  hamming = matrix_method(.hamming, "Hamming distance"),
  jaccard = matrix_method(.jaccard, "Jaccard distance",
    similarity_description = "Jaccard similarity"),
  gower = matrix_method(.gower, "Gower distance")
)

.similarity_descriptions <- vapply(
  .distance_methods, `[[`, character(1), "similarity_description"
)
.supports_similarity <- !is.na(.similarity_descriptions)

check_details <- function(details) {
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("details must be TRUE or FALSE.")
  }
}

#' List Distance, Dissimilarity and Similarity Methods
#'
#' [fdist_methods()] lists the distances and dissimilarities accepted by [fdist()].
#' [fsimil_methods()] lists the subset also available as similarities in [fsimil()].
#'
#' @param details A single logical value. Include method details if `TRUE`.
#' @return By default, both functions return a character vector of method names.
#'   With `details = TRUE`, both return a data frame with `method` and
#'   `description`. Descriptions refer to the measure returned by the corresponding
#'   function. For example, `jaccard` gives Jaccard distance in [fdist()] and
#'   Jaccard similarity in [fsimil()]. The [fdist_methods()] table also includes
#'   a logical `similarity` column indicating support for [fsimil()].
#' @examples
#' fdist_methods()
#' fdist_methods(details = TRUE)
#' fsimil_methods()
#' fsimil_methods(details = TRUE)
#' @export
fdist_methods <- function(details = FALSE) {
  check_details(details)
  methods <- names(.distance_methods)
  if (!details) return(methods)
  data.frame(
    method = methods,
    description = vapply(.distance_methods, `[[`, character(1), "description"),
    similarity = .supports_similarity,
    row.names = NULL
  )
}

#' @rdname fdist_methods
#' @export
fsimil_methods <- function(details = FALSE) {
  check_details(details)
  descriptions <- .similarity_descriptions[.supports_similarity]
  if (!details) return(names(descriptions))
  data.frame(
    method = names(descriptions),
    description = descriptions,
    row.names = NULL
  )
}
