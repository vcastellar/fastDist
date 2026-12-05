# Reproducible benchmark: fastDist vs parallelDist, proxy and rdist
# -----------------------------------------------------------------------------
# Compares the time needed to compute the pairwise cross-distance matrix
# between the rows of two matrices A (m x k) and B (n x k) for every metric
# that fastDist shares with the packages parallelDist, proxy and rdist.
#
# How each package computes cross distances:
#   * fastDist::fdist(A, B, ...)  -- native cross distances.
#   * proxy::dist(A, B, ...)      -- native cross distances.
#   * rdist::cdist(A, B, ...)     -- native cross distances.
#   * parallelDist::parDist()     -- square matrices over one input only, so
#     we stack rbind(A, B), compute the full square matrix and extract the
#     A x B block (rows 1:m, columns (m+1):(m+n)). The extra work is part of
#     what a user would have to do in practice, so it is included in the
#     timing.
#
# Before timing, the results of every package are checked against fastDist
# (maximum absolute difference), so that we only compare implementations that
# agree on the answer.
#
# Missing packages and unsupported package/method pairs are skipped
# gracefully, so the script can be run with any subset of the four packages
# installed.
#
# Usage:
#   Rscript benchmark/benchmark_comparison.R
# or, from an interactive session:
#   source("benchmark/benchmark_comparison.R")
#   results <- run_benchmark()
#   plot_benchmark(results)      # requires ggplot2
# Requiere fastDist, microbenchmark, callr y ps.
# parallelDist, proxy, rdist y ggplot2 son opcionales.
# install.packages(c("microbenchmark", "callr", "ps",
#                    "parallelDist", "proxy", "rdist", "ggplot2"))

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
      if (method == "minkowski") fastDist::fdist(A, B, method = method, p = p)
      else fastDist::fdist(A, B, method = method)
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
      d <- if (method == "Minkowski") proxy::dist(A, B, method = method, p = p)
      else proxy::dist(A, B, method = method)
      unclass(as.matrix(d))
    },
    rdist = {
      d <- if (method == "minkowski") rdist::cdist(A, B, metric = method, p = p)
      else rdist::cdist(A, B, metric = method)
      as.matrix(d)
    },
    stop("Paquete desconocido: ", pkg)
  )
}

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
        while (!file.exists(file.path(work, paste0("run-", i)))) Sys.sleep(0.005)
        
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
        while (!file.exists(file.path(work, paste0("next-", i)))) Sys.sleep(0.005)
        rm(result)
      }
      
      do.call(rbind, rows)
    },
    args = list(
      compute = cross_distance, pkg = pkg, A = A, B = B, method = method,
      p = p, times = times, threads = threads, work = work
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
      stop("El proceso de R terminó antes de entregar la medición.")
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
    # El proceso conserva la matriz de salida hasta esta última lectura.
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

run_benchmark <- function(a_rows = 5000L, b_rows = c(1000L, 5000L, 10000L),
                          n_features = 100L, p = 2, times = 5L,
                          methods = method_map$fastDist, tol = 1e-6,
                          threads = 4L, output_dir = "benchmark-resultados") {
  required <- c("fastDist", "microbenchmark", "callr", "ps")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Instala estos paquetes: ", paste(missing, collapse = ", "))
  
  packages <- c("fastDist", "parallelDist", "proxy", "rdist")
  available <- setNames(vapply(packages, requireNamespace, logical(1), quietly = TRUE),
                        packages)
  stopifnot(times >= 1, threads >= 1, all(methods %in% method_map$fastDist))
  
  set.seed(123)
  A_num <- matrix(rnorm(a_rows * n_features), a_rows, n_features)
  A_bin <- matrix(rbinom(a_rows * n_features, 1, 0.5), a_rows, n_features) * 1.0
  
  summary <- repetitions <- data.frame()
  exclusions <- data.frame(
    package = character(), method = character(), b_rows = integer(),
    max_abs_diff = numeric(), reason = character()
  )
  exclude <- function(pkg, method, nb, reason, difference = NA_real_) {
    exclusions[nrow(exclusions) + 1L, ] <<- list(pkg, method, nb, difference, reason)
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
          reason <- if (is.na(method)) "Sin equivalencia en el mapa" else "Paquete no instalado"
          exclude(pkg, metric, nb, reason)
          next
        }
        
        out <- tryCatch(cross_distance(pkg, A, B, method, p, threads), error = identity)
        if (inherits(out, "error")) {
          exclude(pkg, metric, nb, conditionMessage(out))
        } else if (!identical(dim(out), dim(ref))) {
          exclude(pkg, metric, nb, "Dimensiones distintas de la referencia")
        } else {
          difference <- max(abs(out - ref))
          if (is.finite(difference) && difference <= tol) {
            differences[pkg] <- difference
          } else {
            exclude(pkg, metric, nb, "Diferencia no finita o superior a la tolerancia",
                    difference)
          }
        }
        rm(out)
      }
      rm(ref)
      invisible(gc())
      
      for (pkg in names(differences)) {
        n_threads <- if (pkg %in% c("fastDist", "parallelDist")) threads else 1L
        detail <- measure_case(pkg, A, B, method_map[[pkg]][i], p, times, n_threads)
        id <- data.frame(
          package = pkg, method = metric, a_rows = a_rows, b_rows = nb,
          n_features = n_features, threads = n_threads,
          max_abs_diff = unname(differences[pkg])
        )
        repetitions <- rbind(repetitions, cbind(id, detail))
        cores <- detail$effective_cores[is.finite(detail$effective_cores)]
        summary <- rbind(summary, cbind(
          id, mean_seconds = mean(detail$seconds),
          effective_cores = if (length(cores)) mean(cores) else NA_real_,
          peak_rss_mib = max(detail$peak_rss_mib),
          additional_rss_mib = max(detail$additional_rss_mib)
        ))
      }
      message(sprintf("Terminado: %s con %d filas en B", metric, nb))
    }
  }
  
  baseline <- summary[summary$package == "fastDist", c("method", "b_rows", "mean_seconds")]
  names(baseline)[3] <- "fastdist_seconds"
  summary <- merge(summary, baseline, by = c("method", "b_rows"), sort = FALSE)
  summary$speedup_vs_fastdist <- summary$mean_seconds / summary$fastdist_seconds
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(summary, file.path(output_dir, "resumen.csv"), row.names = FALSE)
  write.csv(repetitions, file.path(output_dir, "repeticiones.csv"), row.names = FALSE)
  write.csv(exclusions, file.path(output_dir, "exclusiones.csv"), row.names = FALSE)
  
  version_of <- function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) as.character(packageVersion(pkg))
    else "no instalado"
  }
  session_packages <- unique(c(required, packages, "ggplot2"))
  session <- c(
    paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("CPU lógicas detectadas por R:", parallel::detectCores(logical = TRUE)),
    paste("CPU físicas detectadas por R:", parallel::detectCores(logical = FALSE)),
    paste("RAM total detectada (GiB):",
          round(ps::ps_system_memory()[["total"]] / 1024^3, 2)),
    "El sistema o un contenedor pueden imponer límites inferiores.",
    "", "Versiones de paquetes",
    paste(session_packages, vapply(session_packages, version_of, character(1))),
    "", capture.output(sessionInfo())
  )
  
  writeLines(session, file.path(output_dir, "sesion.txt"))
  writeLines(c(
    "# Informe de pruebas de fastDist", "",
    sprintf("- A: %d filas. B: %s filas. Columnas: %d.",
            a_rows, paste(b_rows, collapse = ", "), n_features),
    sprintf("- Semilla: 123. Minkowski p = %g. Repeticiones: %d. Tolerancia: %g.",
            p, times, tol),
    sprintf("- Combinaciones medidas: %d. Excluidas: %d.", nrow(summary), nrow(exclusions)),
    "", "## Cómo leer las mediciones", "",
    "- Cada combinación tiene un calentamiento fuera de las mediciones.",
    "- Los núcleos efectivos son segundos de CPU del proceso divididos por segundos de pared. Las llamadas de menos de 50 ms se marcan como NA por la resolución del contador de CPU.",
    "- El pico de RAM es el máximo RSS observado con un muestreo de unos 5 ms. Incluye R, bibliotecas y matrices. Los picos muy breves pueden escapar al muestreo.",
    "- La RAM adicional es el mayor incremento observado sobre el RSS previo a cada llamada.",
    "- Un speedup_vs_fastdist mayor que 1 indica que fastDist tardó menos.",
    "", "## Resultados", "", "```",
    capture.output(print(summary, row.names = FALSE, digits = 4)),
    "```", "", "## Exclusiones", "", "```",
    capture.output(print(exclusions, row.names = FALSE)),
    "```", "", "## Sesión", "", "```", session, "```"
  ), file.path(output_dir, "informe.md"))
  
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot <- ggplot2::ggplot(summary, ggplot2::aes(b_rows, mean_seconds, color = package)) +
      ggplot2::geom_point() + ggplot2::geom_line() +
      ggplot2::facet_wrap(~ method, scales = "free_y") +
      ggplot2::labs(x = "Filas de B", y = "Tiempo medio (s)", color = "Paquete")
    ggplot2::ggsave(file.path(output_dir, "tiempos.png"), plot, width = 12, height = 7)
  }
  
  message("Informe y datos: ", normalizePath(output_dir))
  invisible(summary)
}

if (sys.nframe() == 0L) {
  if ("--quick" %in% commandArgs(trailingOnly = TRUE)) {
    run_benchmark(
      a_rows = 20L, b_rows = c(10L, 25L), n_features = 5L, times = 2L,
      methods = c("euclidean", "hamming"), output_dir = "benchmark-resultados-quick"
    )
  } else {
    run_benchmark()
  }
}