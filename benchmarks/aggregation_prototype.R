# Research prototype only; source after loading locpol.with.lolocv.
# Exact (x, fold) grouping; no production code or optimizer settings changed.

aggregate_cv_inputs <- function(x, y, loc, weig) {
  n <- length(y)
  if (!is.numeric(x) || !is.numeric(y) || !is.numeric(weig) ||
      n == 0L || length(x) != n || length(weig) != n || length(loc) != n ||
      any(!is.finite(x)) || any(!is.finite(y)) || any(!is.finite(weig)) ||
      any(weig < 0)) {
    stop("Require equal nonempty finite numeric x, y, weights and nonnegative weights.")
  }
  folds <- as.integer(loc)
  if (anyNA(folds)) stop("CV fold labels must convert to nonmissing integers.")
  ord <- order(x, folds, method = "radix")
  xs <- x[ord]
  fs <- folds[ord]
  new_group <- c(TRUE, xs[-1L] != xs[-n] | fs[-1L] != fs[-n])
  group <- cumsum(new_group)
  starts <- which(new_group)
  G <- length(starts)
  totals <- rowsum(cbind(w = weig[ord], wy = weig[ord] * y[ord]),
                   group, reorder = FALSE)
  W <- totals[, "w"]
  T <- totals[, "wy"]
  if (any(!is.finite(totals))) stop("Non-finite aggregated weight or weighted response.")
  ybar <- numeric(G)
  positive <- W > 0
  ybar[positive] <- T[positive] / W[positive]
  if (any(!is.finite(ybar))) stop("Non-finite aggregated response.")
  A <- sum(weig[ord] * (y[ord] - ybar[group])^2)
  if (!is.finite(A)) stop("Non-finite within-group weighted sum of squares.")
  mapping <- integer(n)
  mapping[ord] <- group
  list(x = xs[starts], y = ybar, weig = W, loc = fs[starts],
       mapping = mapping, A = A, n = n, G = G)
}

aggregated_cv_objective <- function(h, grouped, deg, kernel_type) {
  score <- .C("regCVBwEvalB", as.double(h), as.double(grouped$x),
              as.double(grouped$y), as.double(grouped$weig),
              as.integer(grouped$G), as.integer(grouped$loc),
              as.integer(deg), as.integer(kernel_type), res = double(1),
              PACKAGE = "locpol.with.lolocv")$res
  (grouped$G * score + grouped$A) / grouped$n
}

regCVBwSelC_aggregated <- function(x, y, loc, deg,
                                  kernel = locpol.with.lolocv::gaussK,
                                  weig = rep(1, length(y)),
                                  interval = c(0.0005, 1.5)) {
  if (length(deg) != 1L || !is.numeric(deg) || !is.finite(deg) ||
      deg != floor(deg) || deg < 0 || deg >= 10) {
    stop("deg must be an integer from 0 to 9.")
  }
  grouped <- aggregate_cv_inputs(x, y, loc, weig)
  kernel_type <- locpol.with.lolocv::selKernel(kernel)
  cv_func <- function(h) aggregated_cv_objective(h, grouped, deg, kernel_type)
  stats::optimise(cv_func, interval)$minimum
}
