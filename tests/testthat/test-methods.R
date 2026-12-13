test_that("the catalogue lists all distance methods with descriptions", {
  methods <- fdist_methods()
  expect_identical(methods, c(
    "euclidean", "manhattan", "minkowski", "correlation", "cosine",
    "canberra", "supremum", "squared_euclidean", "bray_curtis",
    "hellinger", "chi_squared", "jensen_shannon", "haversine",
    "standardized_euclidean", "spearman", "mahalanobis", "hamming",
    "jaccard", "gower"
  ))
  info <- fdist_methods(details = TRUE)
  expect_s3_class(info, "data.frame")
  expect_identical(info$method, methods)
  expect_true(all(nzchar(info$description, keepNA = TRUE)))
  expect_identical(info$description[methods == "cosine"], "cosine distance")
})

test_that("method lookup requires one exact name", {
  for (method in list(NULL, NA_character_, "eucl", "Euclidean", 1, c("cosine", "gower"))) {
    expect_error(fdist(matrix(1), method = method), "fdist_methods")
  }
  for (details in list(NULL, NA, 1, c(TRUE, FALSE))) {
    expect_error(fdist_methods(details), "details")
  }
})

test_that("only Minkowski uses p", {
  A <- rbind(c(0, 0), c(3, 4))
  expect_equal(fdist(A, method = "minkowski")[1, 2], 5)
  expect_equal(fdist(A, method = "minkowski", p = 1)[1, 2], 7)
  expect_equal(fdist(A, method = "euclidean", p = 1)[1, 2], 5)
})
