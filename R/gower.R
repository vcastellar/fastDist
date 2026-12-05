gower_data_frame <- function(A, B, type, weights) {
  within <- is.null(B)
  if (within) B <- A
  columns <- names(A)
  if (!length(columns) || anyDuplicated(columns) ||
      !identical(columns, names(B))) {
    stop("A and B must have the same unique column names in the same order.")
  }

  binary <- gower_binary_types(type, columns)
  if (is.null(weights)) weights <- rep(1, length(columns))
  if (!(is.double(weights) || is.integer(weights)) || is.object(weights) ||
      !is.null(dim(weights)) || !length(weights) %in% c(1L, length(columns)) ||
      any(!is.finite(weights) | weights < 0) || !any(weights > 0)) {
    stop("weights must be one finite non-negative number or one per column, with a positive weight.")
  }
  weights <- rep_len(as.double(weights), length(columns))

  x <- matrix(0, nrow(A), length(columns))
  y <- if (within) NULL else matrix(0, nrow(B), length(columns))
  nominal <- asymmetric <- rep(FALSE, length(columns))
  for (j in seq_along(columns)) {
    encoded <- gower_encode(A[[j]], B[[j]], binary[j], columns[j], within)
    x[, j] <- encoded$values[seq_len(nrow(A))]
    if (!within) y[, j] <- encoded$values[nrow(A) + seq_len(nrow(B))]
    nominal[j] <- encoded$type == "nominal"
    asymmetric[j] <- encoded$type == "asymm"
  }

  if (within) y <- x
  result <- .gower_mixed(x, y, nominal, asymmetric, weights)
  dimnames(result) <- list(row.names(A), row.names(B))
  result
}

gower_binary_types <- function(type, columns) {
  binary <- rep("", length(columns))
  if (!is.list(type) || (length(type) &&
      (is.null(names(type)) || anyDuplicated(names(type)) ||
       !all(names(type) %in% c("symm", "asymm"))))) {
    stop("type must be a list with entries named 'symm' or 'asymm'.")
  }
  for (kind in names(type)) {
    indexes <- type[[kind]]
    if (!length(indexes)) next
    if (is.character(indexes)) indexes <- match(indexes, columns)
    if (!(is.double(indexes) || is.integer(indexes)) || !is.null(dim(indexes)) ||
        anyNA(indexes) ||
        any(indexes < 1 | indexes > length(columns) | indexes != trunc(indexes))) {
      stop("Binary columns must be specified by valid column names or indices.")
    }
    if (any(nzchar(binary[indexes]))) {
      stop("A column cannot be both symmetric and asymmetric binary.")
    }
    binary[indexes] <- kind
  }
  binary
}

gower_column_type <- function(x) {
  if (!is.null(dim(x))) return("unsupported")
  if (is.ordered(x)) return("ordinal")
  if (is.factor(x) || is.character(x)) return("nominal")
  if (is.logical(x)) return("asymm")
  if ((is.double(x) || is.integer(x)) && !is.object(x)) return("numeric")
  "unsupported"
}

gower_encode <- function(x, y, binary, column, within) {
  x_type <- gower_column_type(x)
  y_type <- gower_column_type(y)
  if ("unsupported" %in% c(x_type, y_type)) {
    stop("Unsupported Gower column type in '", column, "'.")
  }

  if (nzchar(binary)) {
    if (is.factor(x)) x <- as.character(x)
    if (is.factor(y)) y <- as.character(y)
    if (is.logical(x)) x <- as.integer(x)
    if (is.logical(y)) y <- as.integer(y)
    values <- if (within) x else c(x, y)
    if (any(!is.na(values) & !values %in% c(0, 1))) {
      stop("Binary Gower column '", column, "' must contain only 0, 1 or NA.")
    }
    return(list(values = as.double(values), type = binary))
  }

  if (x_type != y_type) {
    stop("Incompatible Gower column types for '", column, "'.")
  }
  if (x_type == "ordinal" && !identical(levels(x), levels(y))) {
    stop("Ordered Gower column '", column, "' must have the same levels in the same order.")
  }
  if (x_type == "nominal") {
    labels <- if (within) as.character(x) else c(as.character(x), as.character(y))
    return(list(values = match(labels, unique(labels[!is.na(labels)])), type = x_type))
  }

  values <- if (within) as.double(x) else c(as.double(x), as.double(y))
  if (x_type %in% c("numeric", "ordinal")) {
    if (any(is.infinite(values))) {
      stop("Gower column '", column, "' must not contain infinite values.")
    }
    observed <- !is.na(values)
    if (any(observed)) {
      bounds <- range(values[observed])
      span <- diff(bounds)
      if (is.infinite(span)) {
        scale <- max(abs(bounds))
        values <- values / scale
        bounds <- bounds / scale
        span <- diff(bounds)
      }
      values <- (values - bounds[1L]) / if (span == 0) 1 else span
    }
  }
  list(values = values, type = x_type)
}
