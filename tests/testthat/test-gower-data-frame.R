test_that("mixed Gower matches daisy for weighted within-table distances", {
  skip_if_not_installed("cluster")
  x <- data.frame(
    score = c(2, 5, NA, 12, 3),
    constant = rep(4, 5),
    group = factor(c("red", "red", "blue", NA, "green")),
    level = ordered(c("medium", "low", "high", "high", NA),
                    levels = c("low", "medium", "unused", "high")),
    present = c(TRUE, FALSE, NA, FALSE, TRUE),
    active = c(0L, 0L, 1L, 1L, NA_integer_)
  )
  weights <- c(2, 0, 3, 1, 4, 2)
  ref <- cluster::daisy(x, metric = "gower", type = list(symm = "active"),
                        weights = weights, warnAsym = FALSE)
  result <- fdist(x, method = "gower", type = list(symm = 6L), weights = weights)
  expect_equal(unname(result), unname(as.matrix(ref)))
  expect_identical(dimnames(result), rep(list(row.names(x)), 2))
})

test_that("Gower cross distances use pooled ranges and compare category labels", {
  ranks <- c("low", "mid", "high")
  A <- data.frame(
    score = c(10, 20),
    group = factor(c("green", "red"), levels = c("green", "red")),
    level = ordered(c("mid", "high"), levels = ranks),
    binary = c(0, 1),
    row.names = c("a1", "a2")
  )
  B <- data.frame(
    score = c(40, 10, NA),
    group = factor(c("red", "blue", "green"), levels = c("red", "blue", "green")),
    level = ordered(c("low", "mid", "high"), levels = ranks),
    binary = c(1L, 0L, 0L),
    row.names = c("b1", "b2", "b3")
  )
  options <- list(asymm = "binary")
  result <- fdist(A, B, method = "gower", type = options)
  expect_identical(dimnames(result), list(row.names(A), row.names(B)))
  expect_equal(result, t(fdist(B, A, method = "gower", type = options)))
  expect_equal(result["a1", "b1"], (1 + 1 + 0.5 + 1) / 4)
  expect_equal(result["a2", "b1"], (20 / 30 + 0 + 1 + 0) / 4)

  skip_if_not_installed("cluster")
  ref <- as.matrix(cluster::daisy(rbind(A, B), metric = "gower", type = options))
  expect_equal(result, ref[row.names(A), row.names(B)])
})

test_that("Gower omits missing and jointly absent values by pair", {
  x <- data.frame(group = c("a", NA, NA, "b"),
                  present = c(FALSE, FALSE, NA, TRUE))
  d <- fdist(x, method = "gower")
  expect_equal(d[1, 4], 1)
  expect_equal(d[1, 2], NA_real_)
  expect_equal(d[2, 4], 1)
  expect_equal(d[3, 4], NA_real_)
  expect_equal(unname(diag(d)), rep(0, 4))
  expect_equal(fdist(x, method = "gower", type = list(symm = "present"))[1, 2], 0)
  expect_equal(fdist(x, method = "gower", weights = c(1, 0))[2, 4], NA_real_)
  expect_equal(fdist(x[2, , drop = FALSE], x[2, , drop = FALSE],
                     method = "gower")[1, 1], NA_real_)
})

test_that("Gower reports incompatible inputs and options", {
  x <- data.frame(x = c(0, 1, 3), y = ordered(c("a", "b", "c")))
  expect_error(fdist(x, x[, 2:1], method = "gower"), "same unique column names")
  y <- x
  y$x <- factor(y$x)
  expect_error(fdist(x, y, method = "gower"), "Incompatible")
  y <- x
  y$y <- ordered(y$y, levels = rev(levels(y$y)))
  expect_error(fdist(x, y, method = "gower"), "same levels")
  expect_error(fdist(x, method = "gower", type = list(asymm = "x")), "only 0, 1")
  expect_error(fdist(x, method = "gower", type = list(asymm = "missing")), "valid column")
  expect_error(fdist(x, method = "gower", type = list(symm = "x", asymm = "x")),
               "both symmetric and asymmetric")
  expect_error(fdist(x, method = "gower", weights = c(0, 0)), "positive weight")
  expect_error(fdist(x, method = "euclidean", type = list(symm = "x")), "only supported")
})
