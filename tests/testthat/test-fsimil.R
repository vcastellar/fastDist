test_that("cosine and Pearson similarities retain signed values", {
  A <- rbind(c(1, 0), c(0, 1), c(0, 0))
  B <- rbind(c(1, 0), c(-1, 0))
  expect_equal(fsimil(A, B, method = "cosine"),
               rbind(c(1, -1), c(0, 0), c(0, 0)))
  expect_equal(fsimil(A, B, method = "correlation"),
               rbind(c(1, -1), c(-1, 1), c(0, 0)))
})

test_that("Jaccard similarity compares nonzero positions and includes empty sets", {
  A <- rbind(c(2, 0), c(1, -1), c(0, 0))
  expect_equal(fsimil(A, method = "jaccard"), rbind(
    c(1, 0.5, 0),
    c(0.5, 1, 0),
    c(0, 0, 1)
  ))
  expect_error(fsimil(A, method = "euclidean"), "method must be one")
})
