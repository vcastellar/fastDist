expect_same_matrix <- function(actual, reference, metric) {
  reference <- as.matrix(reference)
  values <- matrix(as.double(reference), nrow(reference), ncol(reference))
  expect_equal(unname(actual), values, tolerance = 1e-8, info = metric)
}

check_numeric_distances <- function(reference, maximum_method) {
  # Unequal row counts expose transposed cross-distance results. The 3 x 4
  # output also stays below the size at which some Rfast 2.1.5.2 builds
  # return zeros. The benchmark validates larger outputs separately.
  A <- rbind(c(0.5, 2, -4, 0.2), c(2, 3, 1, -0.5), c(-3, 1, 2, 4))
  B <- rbind(c(1, -2, 3, 4), c(-4, 3, 2, 1), c(1.3, 1.1, 2.1, 0.7),
             c(3, 0.9, -1, 0.1))
  methods <- c(euclidean = "euclidean", manhattan = "manhattan",
               minkowski = "minkowski", canberra = "canberra",
               supremum = maximum_method)

  for (metric in names(methods)) {
    # With nonnegative inputs, the Canberra denominator conventions agree.
    x <- if (metric == "canberra") abs(A) else A
    y <- if (metric == "canberra") abs(B) else B
    options <- if (metric == "minkowski") list(p = 3) else list()
    expected <- do.call(reference, c(list(x, y, methods[[metric]]), options))
    expect_same_matrix(fdist(x, y, method = metric, p = 3), expected, metric)
  }
}

agreement_binary_inputs <- list(
  A = rbind(c(1, 0, 1, 1), c(0, 1, 0, 0), c(1, 1, 0, 0)),
  B = rbind(c(1, 0, 0, 0), c(1, 0, 1, 0), c(1, 1, 1, 1), c(0, 0, 0, 1))
)

agreement_signed_inputs <- list(
  A = rbind(c(1, -2, 3), c(1, 1, -1), c(3, 2, 1)),
  B = rbind(c(-1, 2, -3), c(1, 1, 0), c(1, -1, 1), c(-1, 0, 1))
)

test_that("cross distances agree with parallelDist", {
  skip_if_not_installed("parallelDist")
  reference <- function(A, B, method, ...) {
    combined <- as.matrix(parallelDist::parDist(
      rbind(A, B), method = method, threads = 1L, ...
    ))
    combined[seq_len(nrow(A)), nrow(A) + seq_len(nrow(B)), drop = FALSE]
  }
  check_numeric_distances(reference, maximum_method = "maximum")

  A <- agreement_binary_inputs$A
  B <- agreement_binary_inputs$B
  expect_same_matrix(fdist(A, B, method = "jaccard"), reference(A, B, "binary"),
                     "jaccard")
  # parallelDist reports the proportion of mismatches. fastDist counts them.
  expect_same_matrix(fdist(A, B, method = "hamming"),
                     ncol(A) * reference(A, B, "hamming"), "hamming")
})

test_that("cross distances and similarities agree with proxy", {
  skip_if_not_installed("proxy")
  reference <- function(A, B, method, ...) proxy::dist(A, B, method = method, ...)
  check_numeric_distances(reference, maximum_method = "Chebyshev")

  A <- agreement_binary_inputs$A
  B <- agreement_binary_inputs$B
  expect_same_matrix(fdist(A, B, method = "jaccard"),
                     proxy::dist(A, B, method = "Jaccard"), "jaccard distance")
  expect_same_matrix(fsimil(A, B, method = "jaccard"),
                     proxy::simil(A, B, method = "Jaccard"), "jaccard similarity")

  A <- agreement_signed_inputs$A
  B <- agreement_signed_inputs$B
  for (metric in c("cosine", "correlation")) {
    expect_same_matrix(fsimil(A, B, method = metric),
                       proxy::simil(A, B, method = metric), metric)
  }
})

test_that("cross distances agree with rdist", {
  skip_if_not_installed("rdist")
  reference <- function(A, B, method, ...) rdist::cdist(A, B, metric = method, ...)
  check_numeric_distances(reference, maximum_method = "maximum")

  A <- agreement_binary_inputs$A
  B <- agreement_binary_inputs$B
  expect_same_matrix(fdist(A, B, method = "jaccard"), reference(A, B, "jaccard"),
                     "jaccard")
  # rdist also reports the proportion of mismatches.
  expect_same_matrix(fdist(A, B, method = "hamming"),
                     ncol(A) * reference(A, B, "hamming"), "hamming")
})

test_that("cross distances and cosine similarity agree with Rfast", {
  skip_if_not_installed("Rfast")
  reference <- function(A, B, method, ...) Rfast::dista(A, B, type = method, ...)
  check_numeric_distances(reference, maximum_method = "maximum")

  A <- agreement_signed_inputs$A
  B <- agreement_signed_inputs$B
  expect_same_matrix(fsimil(A, B, method = "cosine"),
                     reference(A, B, "cosine"), "cosine similarity")
})

test_that("cross Gower on mixed data agrees with proxy", {
  skip_if_not_installed("proxy")
  # Ordinal endpoints and the two binary values occur in both inputs.
  A <- data.frame(
    score = c(1, NA, 8),
    group = factor(c("red", "red", "blue")),
    grade = ordered(c("low", "high", "mid"), levels = c("low", "mid", "high")),
    present = c(FALSE, TRUE, FALSE),
    active = c(1L, 0L, 0L)
  )
  B <- data.frame(
    score = c(24, 11, 6, NA),
    group = factor(c("blue", "red", NA, "red")),
    grade = ordered(c("mid", "low", "high", "mid"), levels = c("low", "mid", "high")),
    present = c(TRUE, FALSE, TRUE, FALSE),
    active = c(0L, 0L, 1L, 1L)
  )
  expected <- proxy::dist(A, B, method = "Gower")
  expect_same_matrix(fdist(A, B, method = "gower", type = list(symm = "active")),
                     expected, "Gower")
})
