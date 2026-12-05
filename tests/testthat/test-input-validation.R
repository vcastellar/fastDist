test_that("native distance backends reject incompatible matrix dimensions", {
  A <- matrix(1:6, ncol = 3)
  B <- matrix(1:6, ncol = 2)
  methods <- setdiff(fdistregistry$get_entry_names(), "mahalanobis")

  for (metric in methods) {
    expect_error(fdist(A, B, method = metric), "same positive number of columns")
  }
  expect_error(fsimil(A, B, method = "cosine"), "same positive number of columns")
  expect_error(fdist(matrix(numeric(0), nrow = 2, ncol = 0), method = "euclidean"),
               "same positive number of columns")
})

test_that("distance-specific preconditions fail with informative errors", {
  A <- matrix(1:6, ncol = 3)
  expect_error(fdist(A[1, , drop = FALSE], method = "mahalanobis"),
               "at least two rows")
  expect_error(fdist(A, method = "minkowski", p = 0), "positive and finite")
  expect_error(fdist(A, method = "minkowski", p = Inf), "positive and finite")
  A[1, 1] <- NA
  expect_error(fdist(A, method = "spearman"), "requires finite values")
})
