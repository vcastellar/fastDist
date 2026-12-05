# Reproducible benchmark: fastDist distances and similarities
# -----------------------------------------------------------------------------
# Compares cross distances with parallelDist, proxy, rdist, and Rfast.
# Row similarities are compared with proxy::simil() and, for cosine,
# Rfast::dista(). Mixed-type Gower is compared with
# cluster::daisy() within one table and with proxy::dist() across two tables.
#
# parallelDist computes a square distance matrix. Its benchmark includes
# stacking A and B, computing that matrix, and extracting the A x B block.
#
# Before timing, each competitor's result is checked against fastDist using
# the maximum absolute difference. Missing packages, unsupported methods,
# errors, and results outside the tolerance are recorded as exclusions.
# Rfast 2.1.5.2 can return zero-filled matrices on some builds. The same
# correctness check excludes those results when they differ from fastDist.
#
# Required packages: fastDist, microbenchmark, callr, and ps.
# Optional packages: parallelDist, proxy, rdist, Rfast, cluster, and ggplot2.
#
# install.packages(c("microbenchmark", "callr", "ps",
#                    "parallelDist", "proxy", "rdist", "Rfast", "cluster", "ggplot2"))
#
# Run the full benchmark:
#   Rscript benchmark_comparison.R
# Run a small check:
#   Rscript benchmark_comparison.R --quick
# Or source the script interactively:
#   source("benchmark_comparison.R")
#   results <- run_benchmark()
#   results <- run_benchmark(methods = c("gower_mixed_cross", "gower_mixed_within"),
#                            mixed_rows = c(100L, 500L))
#
# Output: benchmark-results/report.txt, session.txt, summary.csv,
# repetitions.csv, exclusions.csv, and timings.png (requires ggplot2).
# The quick run writes to benchmark-results-quick/.

method_map <- data.frame(
  fastDist = c("euclidean", "manhattan", "minkowski", "canberra",
               "supremum", "hamming", "jaccard", "cosine_similarity",
               "correlation_similarity", "jaccard_similarity",
               "gower_mixed_cross", "gower_mixed_within"),
  parallelDist = c("euclidean", "manhattan", "minkowski", "canberra",
                   "maximum", "hamming", "binary", rep(NA_character_, 5)),
  proxy = c("Euclidean", "Manhattan", "Minkowski", "Canberra",
            "Chebyshev", NA, "Jaccard", "cosine", "correlation", "Jaccard",
            "Gower", NA),
  rdist = c("euclidean", "manhattan", "minkowski", "canberra",
            "maximum", "hamming", "jaccard", rep(NA_character_, 5)),
  Rfast = c("euclidean", "manhattan", "minkowski", "canberra", "maximum",
            NA, NA, "cosine", rep(NA_character_, 4)),
  cluster = c(rep(NA_character_, 11), "gower"),
  scenario = c(rep("cross_distance", 7), rep("cross_similarity", 3),
               "mixed_gower_cross", "mixed_gower_within"),
  binary = c(rep(FALSE, 5), TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
  stringsAsFactors = FALSE
)

mixed_gower_data <- function(n) {
  groups <- c("a", "b", "c")
  grades <- c("low", "medium", "high")
  x <- data.frame(
    score = rnorm(n),
    group = factor(sample(groups, n, replace = TRUE), levels = groups),
    grade = ordered(sample(grades, n, replace = TRUE), levels = grades),
    present = sample(c(FALSE, TRUE), n, replace = TRUE),
    active = sample(0:1, n, replace = TRUE)
  )
  # Ensure both tables use the same ordinal endpoints and binary scales.
  x$grade[1:2] <- grades[c(1, 3)]
  x$present[1:2] <- c(FALSE, TRUE)
  x$active[1:2] <- 0:1
  # Exercise missing values in the numeric and nominal columns.
  x$score[1L] <- NA_real_
  x$group[2L] <- NA
  if (n > 2L) {
    x$score[sample.int(n, n %/% 10L)] <- NA_real_
    x$group[sample.int(n, n %/% 10L)] <- NA
  }
  x
}

compute_case <- function(pkg, A, B, method, p, threads, scenario) {
  if (pkg == "Rfast") {
    # dista() returns signed cosine similarity when type is "cosine".
    return(Rfast::dista(A, B, type = method, p = p,
                       parallel = method == "euclidean" && threads > 1L))
  }
  if (scenario == "cross_similarity") {
    if (pkg == "fastDist") {
      return(fastDist::fsimil(A, B, method = sub("_similarity$", "", method)))
    }
    return(as.matrix(proxy::simil(A, B, method = method)))
  }
  if (scenario == "mixed_gower_within" || scenario == "mixed_gower_cross") {
    if (pkg == "fastDist") {
      return(fastDist::fdist(A, B, method = "gower", type = list(symm = "active")))
    }
    if (pkg == "cluster") {
      return(as.matrix(cluster::daisy(A, metric = method,
                                      type = list(symm = "active"),
                                      warnAsym = FALSE)))
    }
    return(as.matrix(proxy::dist(A, B, method = method)))
  }

  switch(
    pkg,
    fastDist = {
      if (method == "minkowski") {
        fastDist::fdist(A, B, method = method, p = p)
      } else {
        fastDist::fdist(A, B, method = method)
      }
    },
    parallelDist = {
      M <- rbind(A, B)
      d <- if (method == "minkowski") {
        parallelDist::parDist(M, method = method, p = p, threads = threads)
      } else {
        parallelDist::parDist(M, method = method, threads = threads)
      }
      as.matrix(d)[seq_len(nrow(A)), nrow(A) + seq_len(nrow(B)), drop = FALSE]
    },
    proxy = {
      d <- if (method == "Minkowski") {
        proxy::dist(A, B, method = method, p = p)
      } else {
        proxy::dist(A, B, method = method)
      }
      unclass(as.matrix(d))
    },
    rdist = {
      d <- if (method == "minkowski") {
        rdist::cdist(A, B, metric = method, p = p)
      } else {
        rdist::cdist(A, B, metric = method)
      }
      as.matrix(d)
    },
    stop("Unknown package: ", pkg)
  )
}

# Run each case in a separate R process so the parent can sample its RSS.
measure_case <- function(pkg, A, B, method, p, times, threads, scenario) {
  work <- tempfile("fastdist-")
  dir.create(work)
  worker <- NULL
  
  on.exit({
    if (!is.null(worker) && worker$is_alive()) worker$kill()
    unlink(work, recursive = TRUE)
  })
  
  worker <- callr::r_bg(
    function(compute, pkg, A, B, method, p, times, threads, scenario, work) {
      invisible(compute(pkg, A, B, method, p, threads, scenario))
      rows <- vector("list", times)
      
      for (i in seq_len(times)) {
        invisible(gc())
        file.create(file.path(work, paste0("ready-", i)))
        while (!file.exists(file.path(work, paste0("run-", i)))) {
          Sys.sleep(0.005)
        }
        
        cpu_start <- proc.time()
        start <- microbenchmark::get_nanotime()
        result <- compute(pkg, A, B, method, p, threads, scenario)
        seconds <- (microbenchmark::get_nanotime() - start) / 1e9
        cpu_seconds <- sum((proc.time() - cpu_start)[1:2])
        
        rows[[i]] <- data.frame(
          repetition = i,
          seconds = seconds,
          cpu_seconds = cpu_seconds,
          effective_cores = if (seconds >= 0.05) cpu_seconds / seconds else NA_real_
        )
        
        file.create(file.path(work, paste0("done-", i)))
        while (!file.exists(file.path(work, paste0("next-", i)))) {
          Sys.sleep(0.005)
        }
        rm(result)
      }
      
      do.call(rbind, rows)
    },
    args = list(
      compute = compute_case,
      pkg = pkg,
      A = A,
      B = B,
      method = method,
      p = p,
      times = times,
      threads = threads,
      scenario = scenario,
      work = work
    ),
    env = c(
      callr::rcmd_safe_env(),
      OMP_NUM_THREADS = as.character(threads),
      OMP_DYNAMIC = "FALSE",
      OPENBLAS_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      BLIS_NUM_THREADS = "1"
    )
  )
  
  handle <- ps::ps_handle(worker$get_pid())
  rss_mib <- function() ps::ps_memory_info(handle)[["rss"]] / 1024^2
  
  check_worker <- function() {
    if (!worker$is_alive()) {
      worker$get_result()
      stop("The R worker exited before reporting a measurement.")
    }
  }
  
  baseline <- peak <- numeric(times)
  
  for (i in seq_len(times)) {
    while (!file.exists(file.path(work, paste0("ready-", i)))) {
      check_worker()
      Sys.sleep(0.005)
    }
    
    baseline[i] <- peak[i] <- rss_mib()
    file.create(file.path(work, paste0("run-", i)))
    
    while (!file.exists(file.path(work, paste0("done-", i)))) {
      check_worker()
      peak[i] <- max(peak[i], rss_mib())
      Sys.sleep(0.005)
    }
    
    # The worker retains the output matrix until this final reading.
    peak[i] <- max(peak[i], rss_mib())
    file.create(file.path(work, paste0("next-", i)))
  }
  
  worker$wait()
  rows <- worker$get_result()
  rows$rss_before_mib <- baseline
  rows$peak_rss_mib <- peak
  rows$additional_rss_mib <- peak - baseline
  rows
}

run_benchmark <- function(a_rows = 5000L,
                          b_rows = c(1000L, 5000L, 10000L),
                          n_features = 100L,
                          p = 2,
                          times = 5L,
                          methods = method_map$fastDist,
                          tol = 1e-6,
                          threads = 4L,
                          output_dir = "benchmark-results",
                          mixed_rows = c(100L, 500L, 1000L)) {
  required <- c("fastDist", "microbenchmark", "callr", "ps")
  missing <- required[
    !vapply(required, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop("Install these packages: ", paste(missing, collapse = ", "))
  }
  
  packages <- c("fastDist", "parallelDist", "proxy", "rdist", "Rfast", "cluster")
  available <- setNames(
    vapply(packages, requireNamespace, logical(1), quietly = TRUE),
    packages
  )
  stopifnot(times >= 1, threads >= 1, length(methods) > 0L,
            all(methods %in% method_map$fastDist))
  selected <- which(method_map$fastDist %in% methods)
  matrix_cases <- selected[method_map$scenario[selected] %in%
                             c("cross_distance", "cross_similarity")]
  mixed_cases <- setdiff(selected, matrix_cases)
  if (length(mixed_cases)) {
    stopifnot(length(mixed_rows) > 0L, all(is.finite(mixed_rows)),
              all(mixed_rows >= 2 & mixed_rows == trunc(mixed_rows)))
  }
  if ((length(mixed_cases) || any(method_map$scenario[selected] == "cross_similarity")) &&
      !"fsimil" %in% getNamespaceExports("fastDist")) {
    stop("Install fastDist with fsimil() and mixed-data Gower support before benchmarking.")
  }

  summary <- repetitions <- data.frame()
  exclusions <- data.frame(
    package = character(),
    method = character(),
    scenario = character(),
    a_rows = integer(),
    b_rows = integer(),
    max_abs_diff = numeric(),
    reason = character()
  )

  benchmark_case <- function(A, B, i) {
    metric <- method_map$fastDist[i]
    scenario <- method_map$scenario[i]
    nr_a <- nrow(A)
    nr_b <- if (is.null(B)) NA_integer_ else nrow(B)
    dimensions <- c(nr_a, if (is.null(B)) nr_a else nr_b)
    competitors <- switch(
      scenario,
      cross_distance = c("parallelDist", "proxy", "rdist", "Rfast"),
      cross_similarity = c("proxy", "Rfast"),
      mixed_gower_cross = "proxy",
      mixed_gower_within = "cluster"
    )
    exclude <- function(pkg, reason, difference = NA_real_) {
      exclusions[nrow(exclusions) + 1L, ] <<- list(
        pkg, metric, scenario, nr_a, nr_b, difference, reason
      )
    }

    ref <- compute_case("fastDist", A, B, metric, p, threads, scenario)
    stopifnot(identical(dim(ref), dimensions),
              any(is.finite(ref)), all(is.finite(ref) | is.na(ref)))
    differences <- c(fastDist = 0)

    for (pkg in competitors) {
      method <- method_map[[pkg]][i]
      if (is.na(method) || !available[[pkg]]) {
        reason <- if (is.na(method)) {
          "No corresponding method in the method map"
        } else {
          "Package not installed"
        }
        exclude(pkg, reason)
        next
      }

      out <- tryCatch(compute_case(pkg, A, B, method, p, threads, scenario),
                      error = identity)
      if (inherits(out, "error")) {
        exclude(pkg, conditionMessage(out))
      } else if (!identical(dim(out), dim(ref))) {
        exclude(pkg, "Dimensions differ from the reference")
      } else if ((anyNA(out) || anyNA(ref)) && any(is.na(out) != is.na(ref))) {
        exclude(pkg, "Missing values differ from the reference")
      } else {
        difference <- max(abs(out - ref), na.rm = TRUE)
        if (is.finite(difference) && difference <= tol) {
          differences[pkg] <- difference
        } else {
          exclude(pkg, "Difference is non-finite or exceeds the tolerance", difference)
        }
      }
      rm(out)
    }

    rm(ref)
    invisible(gc())

    for (pkg in names(differences)) {
      uses_threads <- pkg %in% c("fastDist", "parallelDist") ||
        (pkg == "Rfast" && metric == "euclidean")
      n_threads <- if (uses_threads) threads else 1L
      detail <- measure_case(pkg, A, B, method_map[[pkg]][i], p, times, n_threads,
                             scenario)
      id <- data.frame(
        package = pkg,
        method = metric,
        scenario = scenario,
        a_rows = nr_a,
        b_rows = nr_b,
        n_features = ncol(A),
        threads = n_threads,
        max_abs_diff = unname(differences[pkg])
      )
      repetitions <<- rbind(repetitions, cbind(id, detail))
      cores <- detail$effective_cores[is.finite(detail$effective_cores)]
      summary <<- rbind(summary, cbind(
        id,
        mean_seconds = mean(detail$seconds),
        effective_cores = if (length(cores)) mean(cores) else NA_real_,
        peak_rss_mib = max(detail$peak_rss_mib),
        additional_rss_mib = max(detail$additional_rss_mib)
      ))
    }
    size <- if (is.null(B)) sprintf("%d rows within A", nr_a)
            else sprintf("%d x %d row pairs", nr_a, nr_b)
    message(sprintf("Completed: %s (%s)", metric, size))
  }

  set.seed(123)
  if (length(matrix_cases)) {
    A_num <- matrix(rnorm(a_rows * n_features), a_rows, n_features)
    A_bin <- matrix(rbinom(a_rows * n_features, 1, 0.5), a_rows, n_features) * 1.0
    for (nb in b_rows) {
      B_num <- matrix(rnorm(nb * n_features), nb, n_features)
      B_bin <- matrix(rbinom(nb * n_features, 1, 0.5), nb, n_features) * 1.0

      for (i in matrix_cases) {
        A <- if (method_map$binary[i]) A_bin else A_num
        B <- if (method_map$binary[i]) B_bin else B_num
        if (method_map$scenario[i] == "cross_similarity") {
          if (method_map$binary[i]) {
            # Give every row at least one set member.
            A[rowSums(A) == 0, 1L] <- 1
            B[rowSums(B) == 0, 1L] <- 1
          } else {
            # Include an opposite pair to exercise signed similarities.
            B[1L, ] <- -A[1L, ]
          }
        }
        benchmark_case(A, B, i)
      }
    }
  }

  # Give mixed Gower its own sizes and RNG stream for reproducible comparisons.
  if (length(mixed_cases)) {
    set.seed(123)
    for (n in mixed_rows) {
      A <- mixed_gower_data(n)
      B <- mixed_gower_data(n)
      for (i in mixed_cases) {
        target <- if (method_map$scenario[i] == "mixed_gower_within") NULL else B
        benchmark_case(A, target, i)
      }
    }
  }

  keys <- c("scenario", "method", "a_rows", "b_rows", "n_features")
  baseline <- summary[summary$package == "fastDist", c(keys, "mean_seconds")]
  names(baseline)[length(keys) + 1L] <- "fastdist_seconds"
  summary <- merge(summary, baseline, by = keys, sort = FALSE)
  summary$speedup_vs_fastdist <- summary$mean_seconds / summary$fastdist_seconds
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
  write.csv(repetitions, file.path(output_dir, "repetitions.csv"), row.names = FALSE)
  write.csv(exclusions, file.path(output_dir, "exclusions.csv"), row.names = FALSE)
  
  version_of <- function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) {
      as.character(packageVersion(pkg))
    } else {
      "not installed"
    }
  }
  
  session_packages <- unique(c(required, packages, "ggplot2", "RcppArmadillo"))
  session <- c(
    paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Logical CPUs detected by R:", parallel::detectCores(logical = TRUE)),
    paste("Physical CPUs detected by R:", parallel::detectCores(logical = FALSE)),
    paste("Total detected RAM (GiB):",
          round(ps::ps_system_memory()[["total"]] / 1024^3, 2)),
    "The system or container may impose lower limits.",
    "",
    "Package versions",
    paste(session_packages, vapply(session_packages, version_of, character(1))),
    "",
    capture.output(sessionInfo())
  )
  
  writeLines(session, file.path(output_dir, "session.txt"))
  writeLines(c(
    "fastDist benchmark report", "",
    if (length(matrix_cases)) sprintf(
      "- Matrix inputs: A has %d rows, B has %s rows, and both have %d columns.",
      a_rows, paste(b_rows, collapse = ", "), n_features
    ),
    if (length(mixed_cases)) c(
      sprintf("- Mixed Gower: %s rows per table and five columns.",
              paste(mixed_rows, collapse = ", ")),
      "- Mixed data include numeric and nominal missing values, ordered factors,",
      "  asymmetric logicals, and symmetric 0/1 indicators.",
      "- Within-table comparisons report b_rows as NA because they use only A."
    ),
    if (any(method_map$scenario[selected] == "cross_similarity")) c(
      "- Cosine and Pearson cases include oppositely signed rows.",
      "- Jaccard similarity uses nonempty sets."
    ),
    sprintf("- Seed: 123. Minkowski p = %g. Repetitions: %d. Tolerance: %g.",
            p, times, tol),
    sprintf("- Cases measured: %d. Cases excluded: %d.",
            nrow(summary), nrow(exclusions)),
    "", "How to read the measurements", "",
    "- Each case has one untimed warm-up call.",
    paste0(
      "- Effective cores are process CPU seconds divided by elapsed wall-clock ",
      "seconds. Calls shorter than 50 ms report NA because of the CPU timer resolution."
    ),
    paste0(
      "- Peak RAM is the highest resident set size (RSS) observed at roughly 5 ms ",
      "intervals. It includes R, its libraries, and the matrices. Sampling may ",
      "miss very brief peaks."
    ),
    paste0(
      "- Additional RAM is the largest observed increase over the RSS measured ",
      "immediately before each call."
    ),
    "- A speedup_vs_fastdist value greater than 1 means fastDist was faster.",
    "", "Results", "",
    capture.output(print(summary, row.names = FALSE, digits = 4)),
    "", "Exclusions", "",
    capture.output(print(exclusions, row.names = FALSE)),
    "", "Session", "", session
  ), file.path(output_dir, "report.txt"))
  
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_data <- transform(summary, plot_rows = ifelse(is.na(b_rows), a_rows, b_rows))
    plot <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(plot_rows, mean_seconds, color = package)
    ) +
      ggplot2::geom_point() +
      ggplot2::geom_line() +
      ggplot2::facet_wrap(~ method, scales = "free_y") +
      ggplot2::labs(x = "Rows in B (A for within-table cases)",
                    y = "Mean time (s)", color = "Package")
    
    ggplot2::ggsave(
      filename = file.path(output_dir, "timings.png"),
      plot = plot,
      width = 12,
      height = 7,
      units = "in",
      dpi = 300
    )
  } else {
    warning("Install ggplot2 to save timings.png. The text report was saved.",
            call. = FALSE)
  }
  
  message("Report and data: ", normalizePath(output_dir))
  invisible(summary)
}

if (sys.nframe() == 0L) {
  if ("--quick" %in% commandArgs(trailingOnly = TRUE)) {
    run_benchmark(
      a_rows = 20L,
      b_rows = c(10L, 25L),
      n_features = 5L,
      times = 2L,
      methods = c("euclidean", "hamming", "cosine_similarity",
                  "correlation_similarity", "jaccard_similarity",
                  "gower_mixed_cross", "gower_mixed_within"),
      mixed_rows = c(10L, 25L),
      output_dir = "benchmark-results-quick"
    )
  } else {
    run_benchmark()
  }
}
