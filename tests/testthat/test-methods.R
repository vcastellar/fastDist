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

test_that("similarity support matches the catalogue and fsimil dispatch", {
  info <- fdist_methods(details = TRUE)
  expect_setequal(fsimil_methods(), c("cosine", "correlation", "jaccard"))
  expect_identical(info$similarity, info$method %in% fsimil_methods())
  expect_identical(fsimil_methods(), info$method[info$similarity])

  A <- rbind(c(1, 0), c(0, 1))
  B <- matrix(c(-1, 1), nrow = 1)
  for (method in fsimil_methods()) {
    expect_equal(fsimil(A, B, method), 1 - fdist(A, B, method))
  }
  for (method in info$method[!info$similarity]) {
    expect_error(fsimil(A, method = method), "fsimil_methods")
  }
  for (method in list(NULL, NA_character_, "cos", "Cosine", 1, fsimil_methods())) {
    expect_error(fsimil(A, method = method), "fsimil_methods")
  }
})

test_that("similarity descriptions correspond to the measures returned by fsimil", {
  expected <- c(correlation = "Pearson correlation coefficient",
                cosine = "Cosine similarity", jaccard = "Jaccard similarity")
  info <- fsimil_methods(details = TRUE)
  expect_s3_class(info, "data.frame")
  expect_identical(names(info), c("method", "description"))
  expect_identical(info$method, fsimil_methods())
  expect_identical(fsimil_methods(FALSE), fsimil_methods())
  expect_identical(info$description, unname(expected[info$method]))
  distances <- fdist_methods(details = TRUE)
  expect_identical(distances$description[distances$method == "jaccard"],
                   "Jaccard distance")
  for (details in list(NULL, NA, 1, c(TRUE, FALSE))) {
    expect_error(fsimil_methods(details), "details")
  }
})
