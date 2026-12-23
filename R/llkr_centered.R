.llkr_check_options <- function(solver, aggregation, deg, kernel) {
  if (!is.character(solver) || length(solver) != 1L || is.na(solver) ||
      !solver %in% c("legacy", "centered")) {
    stop("solver must be 'legacy' or 'centered'.")
  }
  if (!is.character(aggregation) || length(aggregation) != 1L || is.na(aggregation) ||
      !aggregation %in% c("none", "exact")) {
    stop("aggregation must be 'none' or 'exact'.")
  }
  if ((solver != "legacy" || aggregation != "none") &&
      (!identical(as.numeric(deg), 1) || !identical(kernel, gaussK))) {
    stop("Opt-in LLKR options require degree 1 and locpol.with.lolocv::gaussK.")
  }
}

.llkr_inputs <- function(x, y, weig, loc = NULL) {
  n <- length(y)
  if (!is.numeric(x) || !is.numeric(y) || !is.numeric(weig) || n == 0L ||
      length(x) != n || length(weig) != n || any(!is.finite(x)) ||
      any(!is.finite(y)) || any(!is.finite(weig)) || any(weig < 0)) {
    stop("Opt-in LLKR requires nonempty finite x, y and nonnegative weights of equal length.")
  }
  if (!is.null(loc)) {
    if (length(loc) != n) stop("LLKR fold labels must match the observation count.")
    folds <- as.integer(loc)
    if (anyNA(folds)) stop("LLKR fold labels must convert to nonmissing integers.")
  } else {
    folds <- rep.int(1L, n)
  }
  list(x = x, y = y, weig = weig, loc = folds, n = n)
}

.llkr_aggregate <- function(data) {
  n <- data$n
  ord <- order(data$x, data$loc, method = "radix")
  xs <- data$x[ord]
  fs <- data$loc[ord]
  new_group <- c(TRUE, xs[-1L] != xs[-n] | fs[-1L] != fs[-n])
  group <- cumsum(new_group)
  starts <- which(new_group)
  totals <- rowsum(cbind(w = data$weig[ord], wy = data$weig[ord] * data$y[ord]),
                   group, reorder = FALSE)
  if (any(!is.finite(totals))) stop("Non-finite aggregated LLKR weight or response.")
  W <- totals[, "w"]
  ybar <- numeric(length(starts))
  positive <- W > 0
  ybar[positive] <- totals[positive, "wy"] / W[positive]
  if (any(!is.finite(ybar))) stop("Non-finite aggregated LLKR response.")
  A <- sum(data$weig[ord] * (data$y[ord] - ybar[group])^2)
  if (!is.finite(A)) stop("Non-finite LLKR within-group sum of squares.")
  mapping <- integer(n)
  mapping[ord] <- group
  list(x = xs[starts], y = ybar, weig = W, loc = fs[starts], n = n,
       G = length(starts), A = A, mapping = mapping)
}

.llkr_status_counts <- function(status, group_sizes) {
  vapply(1:4, function(code) sum(group_sizes[status == code]), numeric(1))
}

.llkr_centered_cv <- function(data, h) {
  n <- length(data$x)
  .C("llkr_centered_cv", as.double(data$x), as.double(data$y), as.double(data$weig),
     as.integer(data$loc), as.integer(n), as.double(h), beta0 = double(n),
     beta1 = double(n), status = integer(n), score = double(1),
     PACKAGE = "locpol.with.lolocv")
}

.llkr_select_bw <- function(x, y, loc, deg, kernel, weig, interval, solver,
                            aggregation, diagnostics) {
  data <- .llkr_inputs(x, y, weig, loc)
  if (length(interval) != 2L || any(!is.finite(interval)) ||
      interval[1] <= 0 || interval[1] >= interval[2]) {
    stop("LLKR bandwidth interval must contain two increasing positive finite values.")
  }
  grouped <- if (aggregation == "exact") .llkr_aggregate(data) else NULL
  fit_data <- if (is.null(grouped)) data else grouped
  group_sizes <- if (is.null(grouped)) rep.int(1L, data$n) else
    tabulate(grouped$mapping, nbins = grouped$G)
  trace <- list()
  cv <- function(h) {
    if (solver == "centered") {
      result <- .llkr_centered_cv(fit_data, h)
      score <- result$score
      counts <- .llkr_status_counts(result$status, group_sizes)
    } else {
      score <- .C("regCVBwEvalB", as.double(h), as.double(fit_data$x),
                  as.double(fit_data$y), as.double(fit_data$weig),
                  as.integer(length(fit_data$x)), as.integer(fit_data$loc),
                  as.integer(deg), as.integer(selKernel(kernel)), res = double(1),
                  PACKAGE = "locpol.with.lolocv")$res
      counts <- rep(NA_real_, 4L)
    }
    if (!is.null(grouped)) score <- (grouped$G * score + grouped$A) / grouped$n
    trace[[length(trace) + 1L]] <<- data.frame(
      bandwidth = h, objective = score,
      no_positive_weight = counts[1], zero_kernel_weight = counts[2],
      zero_variance = counts[3], nonfinite = counts[4])
    score
  }
  optimum <- stats::optimise(cv, interval)
  trace <- do.call(rbind, trace)
  selected <- which(trace$bandwidth == optimum$minimum)
  if (!length(selected) || !is.finite(trace$objective[selected[1]])) {
    counts <- colSums(trace[, c("no_positive_weight", "zero_kernel_weight",
                                "zero_variance", "nonfinite"), drop = FALSE])
    stop("LLKR bandwidth selection did not identify a finite objective; ",
         sum(!is.finite(trace$objective)), " non-finite objectives. ",
         "Status totals across evaluations: no_positive_weight=", counts[1],
         ", zero_kernel_weight=", counts[2], ", zero_variance=", counts[3],
         ", nonfinite=", counts[4], ".")
  }
  if (!diagnostics) return(optimum$minimum)
  list(bandwidth = optimum$minimum,
       diagnostics = list(solver = solver, aggregation = aggregation,
                          observations = data$n, groups = length(fit_data$x),
                          interval = interval,
                          evaluations = nrow(trace),
                          nonfinite_objectives = sum(!is.finite(trace$objective)),
                          selected = trace[selected[1], , drop = FALSE], trace = trace))
}

.llkr_final_fit <- function(x, y, xeval, bw, weig, solver, aggregation, DET) {
  data <- .llkr_inputs(x, y, weig)
  if (length(bw) != 1L || !is.finite(bw) || bw <= 0 ||
      !is.numeric(xeval) || any(!is.finite(xeval))) stop("Invalid LLKR evaluation points or bandwidth.")
  grouped <- if (aggregation == "exact") .llkr_aggregate(data) else NULL
  fit_data <- if (is.null(grouped)) data else grouped
  if (solver == "centered") {
    n_eval <- length(xeval)
    fit <- .C("llkr_centered_final", as.double(fit_data$x), as.double(fit_data$y),
              as.double(fit_data$weig), as.integer(length(fit_data$x)), as.double(bw),
              as.double(xeval), as.integer(n_eval), beta0 = double(n_eval),
              beta1 = double(n_eval), den = double(n_eval), status = integer(n_eval),
              det_status = integer(n_eval), PACKAGE = "locpol.with.lolocv")
    result <- data.frame(x = xeval, beta0 = fit$beta0, beta1 = fit$beta1)
    if (DET) result$den <- fit$den
    diag <- list(fit_status = fit$status, determinant_status = fit$det_status)
    if (any(fit$status != 0L) || (DET && any(fit$det_status != 0L))) {
      warning("Centered LLKR returned missing fits or determinants; inspect llkr_diagnostics.")
    }
  } else {
    result <- locPolSmootherC(fit_data$x, fit_data$y, xeval, bw, 1L, gaussK,
                              DET = DET, weig = fit_data$weig)
    diag <- list(fit_status = NULL, determinant_status = NULL)
  }
  diag$solver <- solver
  diag$aggregation <- aggregation
  diag$observations <- data$n
  diag$groups <- length(fit_data$x)
  attr(result, "llkr_diagnostics") <- diag
  result
}
