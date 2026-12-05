# Reproducible benchmark: fastDist vs parallelDist, proxy and rdist
# -----------------------------------------------------------------------------
# Compares the time needed to compute the pairwise cross-distance matrix
# between the rows of two matrices A (m x k) and B (n x k) for every metric
# that fastDist shares with parallelDist, proxy, and rdist.
#
# How each package computes cross distances:
#   * fastDist::fdist(A, B, ...) computes cross distances directly.
#   * proxy::dist(A, B, ...) computes cross distances directly.
#   * rdist::cdist(A, B, ...) computes cross distances directly.
#   * parallelDist::parDist() computes pairwise distances within one matrix.
#     We stack A and B, compute the square distance matrix, and extract the
#     A x B block. The benchmark includes all three operations.
#
# Before timing, each competitor's result is checked against fastDist using
# the maximum absolute difference. Missing packages, unsupported methods,
# errors, and results outside the tolerance are recorded as exclusions.
#
# Required packages: fastDist, microbenchmark, callr, and ps.
# Optional packages: parallelDist, proxy, rdist, and ggplot2.
#
# install.packages(c("microbenchmark", "callr", "ps",
#                    "parallelDist", "proxy", "rdist", "ggplot2"))
#
# Run the full benchmark:
#   Rscript benchmark_comparison.R
# Run a small check:
#   Rscript benchmark_comparison.R --quick
# Or source the script interactively:
#   source("benchmark_comparison.R")
#   results <- run_benchmark()
#
# Output: benchmark-results/report.txt, session.txt, summary.csv,
# repetitions.csv, exclusions.csv, and timings.png (requires ggplot2).
# The quick run writes to benchmark-results-quick/.

method_map <- data.frame(
  fastDist = c("euclidean", "manhattan", "minkowski", "canberra",
               "supremum", "hamming", "jaccard"),
  parallelDist = c("euclidean", "manhattan", "minkowski", "canberra",
                   "maximum", "hamming", "binary"),
  proxy = c("Euclidean", "Manhattan", "Minkowski", "Canberra",
            "Chebyshev", NA, "Jaccard"),
  rdist = c("euclidean", "manhattan", "minkowski", "canberra",
            "maximum", "hamming", "jaccard"),
  binary = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE)
)

cross_distance <- function(pkg, A, B, method, p, threads) {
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
measure_case <- function(pkg, A, B, method, p, times, threads) {
  work <- tempfile("fastdist-")
  dir.create(work)
  worker <- NULL
  
  on.exit({
    if (!is.null(worker) && worker$is_alive()) worker$kill()
    unlink(work, recursive = TRUE)
  })
  
  worker <- callr::r_bg(
    function(compute, pkg, A, B, method, p, times, threads, work) {
      invisible(compute(pkg, A, B, method, p, threads))
      rows <- vector("list", times)
      
      for (i in seq_len(times)) {
        invisible(gc())
        file.create(file.path(work, paste0("ready-", i)))
        while (!file.exists(file.path(work, paste0("run-", i)))) {
          Sys.sleep(0.005)
        }
        
        cpu_start <- proc.time()
        start <- microbenchmark::get_nanotime()
        result <- compute(pkg, A, B, method, p, threads)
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
      compute = cross_distance,
      pkg = pkg,
      A = A,
      B = B,
      method = method,
      p = p,
      times = times,
      threads = threads,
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
                          output_dir = "benchmark-results") {
  required <- c("fastDist", "microbenchmark", "callr", "ps")
  missing <- required[
    !vapply(required, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop("Install these packages: ", paste(missing, collapse = ", "))
  }
  
  packages <- c("fastDist", "parallelDist", "proxy", "rdist")
  available <- setNames(
    vapply(packages, requireNamespace, logical(1), quietly = TRUE),
    packages
  )
  stopifnot(times >= 1, threads >= 1, all(methods %in% method_map$fastDist))
  
  set.seed(123)
  A_num <- matrix(rnorm(a_rows * n_features), a_rows, n_features)
  A_bin <- matrix(rbinom(a_rows * n_features, 1, 0.5), a_rows, n_features) * 1.0
  
  summary <- repetitions <- data.frame()
  exclusions <- data.frame(
    package = character(),
    method = character(),
    b_rows = integer(),
    max_abs_diff = numeric(),
    reason = character()
  )
  
  exclude <- function(pkg, method, nb, reason, difference = NA_real_) {
    exclusions[nrow(exclusions) + 1L, ] <<- list(
      pkg, method, nb, difference, reason
    )
  }
  
  for (nb in b_rows) {
    B_num <- matrix(rnorm(nb * n_features), nb, n_features)
    B_bin <- matrix(rbinom(nb * n_features, 1, 0.5), nb, n_features) * 1.0
    
    for (i in which(method_map$fastDist %in% methods)) {
      metric <- method_map$fastDist[i]
      A <- if (method_map$binary[i]) A_bin else A_num
      B <- if (method_map$binary[i]) B_bin else B_num
      
      ref <- cross_distance("fastDist", A, B, metric, p, threads)
      stopifnot(identical(dim(ref), c(nrow(A), nrow(B))), all(is.finite(ref)))
      differences <- c(fastDist = 0)
      
      for (pkg in setdiff(packages, "fastDist")) {
        method <- method_map[[pkg]][i]
        if (is.na(method) || !available[[pkg]]) {
          reason <- if (is.na(method)) {
            "No corresponding method in the method map"
          } else {
            "Package not installed"
          }
          exclude(pkg, metric, nb, reason)
          next
        }
        
        out <- tryCatch(
          cross_distance(pkg, A, B, method, p, threads),
          error = identity
        )
        if (inherits(out, "error")) {
          exclude(pkg, metric, nb, conditionMessage(out))
        } else if (!identical(dim(out), dim(ref))) {
          exclude(pkg, metric, nb, "Dimensions differ from the reference")
        } else {
          difference <- max(abs(out - ref))
          if (is.finite(difference) && difference <= tol) {
            differences[pkg] <- difference
          } else {
            exclude(
              pkg, metric, nb,
              "Difference is non-finite or exceeds the tolerance",
              difference
            )
          }
        }
        rm(out)
      }
      
      rm(ref)
      invisible(gc())
      
      for (pkg in names(differences)) {
        n_threads <- if (pkg %in% c("fastDist", "parallelDist")) threads else 1L
        detail <- measure_case(
          pkg, A, B, method_map[[pkg]][i], p, times, n_threads
        )
        
        id <- data.frame(
          package = pkg,
          method = metric,
          a_rows = a_rows,
          b_rows = nb,
          n_features = n_features,
          threads = n_threads,
          max_abs_diff = unname(differences[pkg])
        )
        
        repetitions <- rbind(repetitions, cbind(id, detail))
        cores <- detail$effective_cores[is.finite(detail$effective_cores)]
        summary <- rbind(summary, cbind(
          id,
          mean_seconds = mean(detail$seconds),
          effective_cores = if (length(cores)) mean(cores) else NA_real_,
          peak_rss_mib = max(detail$peak_rss_mib),
          additional_rss_mib = max(detail$additional_rss_mib)
        ))
      }
      
      message(sprintf("Completed: %s with %d rows in B", metric, nb))
    }
  }
  
  baseline <- summary[
    summary$package == "fastDist", c("method", "b_rows", "mean_seconds")
  ]
  names(baseline)[3] <- "fastdist_seconds"
  summary <- merge(summary, baseline, by = c("method", "b_rows"), sort = FALSE)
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
  
  session_packages <- unique(c(required, packages, "ggplot2"))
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
    sprintf("- A: %d rows. B: %s rows. Columns: %d.",
            a_rows, paste(b_rows, collapse = ", "), n_features),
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
    plot <- ggplot2::ggplot(
      summary,
      ggplot2::aes(b_rows, mean_seconds, color = package)
    ) +
      ggplot2::geom_point() +
      ggplot2::geom_line() +
      ggplot2::facet_wrap(~ method, scales = "free_y") +
      ggplot2::labs(x = "Rows in B", y = "Mean time (s)", color = "Package")
    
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
      methods = c("euclidean", "hamming"),
      output_dir = "benchmark-results-quick"
    )
  } else {
    run_benchmark()
  }
}