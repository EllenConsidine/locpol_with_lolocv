# Research-only helpers for the isolated centered C prototype.
source(file.path(script_dir, "aggregation_synthetic_helpers.R"))

prepare_centered <- function() {
  setup <- prepare_aggregation_test(script_dir)
  source_c <- normalizePath(file.path(script_dir, "centered_cv_prototype.c"),
                            mustWork = TRUE)
  build <- tempfile("llkr-centered-build-")
  if (!dir.create(build) || !file.copy(source_c, build)) stop("Cannot prepare C prototype.")
  old <- setwd(build)
  on.exit(setwd(old))
  dll <- paste0("centered_research", .Platform$dynlib.ext)
  output <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "SHLIB", "-o", dll, "centered_cv_prototype.c"),
                    stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  list(original = setup$dll, centered = dyn.load(file.path(build, dll)))
}

centered_cv_eval <- function(dat, h, dll, scaled = FALSE) {
  n <- length(dat$x)
  if (length(dat$y) != n || length(dat$w) != n || length(dat$fold) != n ||
      any(!is.finite(c(dat$x, dat$y, dat$w))) || any(dat$w < 0) ||
      anyNA(dat$fold) || !is.finite(h) || h <= 0) stop("Invalid prototype inputs.")
  fit <- .C(getNativeSymbolInfo("centered_cv", PACKAGE = dll),
            as.double(dat$x), as.double(dat$y), as.double(dat$w),
            as.integer(dat$fold), as.integer(n), as.double(h), as.integer(scaled),
            intercept = double(n), slope = double(n), status = integer(n),
            score = double(1))
  list(beta = cbind(fit$intercept, fit$slope), status = fit$status, score = fit$score)
}

centered_grid_eval <- function(dat, xeval, h, dll, scaled = FALSE) {
  n <- length(dat$x)
  fit <- .C(getNativeSymbolInfo("centered_grid", PACKAGE = dll),
            as.double(dat$x), as.double(dat$y), as.double(dat$w), as.integer(n),
            as.double(h), as.integer(scaled), as.double(xeval), as.integer(length(xeval)),
            intercept = double(length(xeval)), slope = double(length(xeval)),
            status = integer(length(xeval)))
  list(beta = cbind(fit$intercept, fit$slope), status = fit$status)
}

centered_scenarios <- function() {
  scenarios <- list(
    linear = make_synthetic_clusters(80L, 8L, signal = "linear", seed = 101L),
    smooth = make_synthetic_clusters(80L, 8L, signal = "smooth", seed = 102L),
    oscillatory = make_synthetic_clusters(80L, 8L, signal = "oscillatory", seed = 103L),
    discrete = make_synthetic_clusters(80L, 8L, exposure = "discrete", seed = 104L),
    skewed = make_synthetic_clusters(80L, 8L, exposure = "skewed", seed = 105L),
    unbalanced = make_synthetic_clusters(80L, 8L, imbalance = TRUE, seed = 106L),
    nearly_flat = make_synthetic_clusters(80L, 8L, signal = "flat", seed = 107L),
    sparse = make_synthetic_clusters(80L, 8L, exposure = "sparse", seed = 108L),
    unequal_cluster = make_synthetic_clusters(40L, 3L, seed = 109L))
  large <- scenarios$unequal_cluster
  extra <- rep(which(large$cluster == large$cluster[1])[1], 350L)
  for (field in c("x", "y", "w", "fold", "cluster"))
    large[[field]] <- c(large[[field]], large[[field]][extra])
  set.seed(110L)
  large$y[(length(large$y) - length(extra) + 1L):length(large$y)] <- rnorm(length(extra))
  scenarios$unequal_cluster <- large
  scenarios$zero_group <- scenarios$smooth
  z <- scenarios$zero_group
  z$w[z$cluster == z$cluster[1L]] <- 0
  z$w[2L] <- 0
  scenarios$zero_group <- z
  scenarios$zero_sparse <- scenarios$sparse
  z <- scenarios$zero_sparse
  z$w[z$x == 0 & z$fold == 1L] <- 0
  scenarios$zero_sparse <- z
  scenarios$no_compression <- scenarios$smooth
  scenarios$no_compression$x <- seq_along(scenarios$smooth$x) / length(scenarios$smooth$x)
  scenarios
}

capture_warnings <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = messages)
}

numeric_comparison <- function(a, b) {
  a <- as.double(a)
  b <- as.double(b)
  if (length(a) != length(b)) stop("Different result lengths.")
  same_na <- identical(is.na(a), is.na(b)) && identical(is.nan(a), is.nan(b)) &&
    identical(is.infinite(a), is.infinite(b)) &&
    identical(a[is.infinite(a)], b[is.infinite(b)])
  finite <- is.finite(a) & is.finite(b)
  delta <- abs(a[finite] - b[finite])
  list(pass = same_na && all(delta <= 1e-5 + 1e-5 * abs(a[finite])),
       missing_ref = sum(!is.finite(a)), missing_candidate = sum(!is.finite(b)),
       max_abs = if (length(delta)) max(delta) else NA_real_,
       max_rel = if (length(delta)) max(delta / pmax(abs(a[finite]), .Machine$double.xmin)) else NA_real_)
}

centered_mpfr_fit <- function(x, y, w, x0, h, precision = 256L, kernel = "exact") {
  mp <- function(z) Rmpfr::mpfr(z, precBits = precision)
  u <- (mp(x) - mp(x0)) / mp(h)
  my <- mp(y)
  q <- if (kernel == "exact") mp(w) * exp(-u * u / 2) else
    mp(w * (exp(-((x - x0) / h)^2 / 2) / sqrt(2 * pi)))
  sw <- sum(q)
  if (sw == 0) return(c(NA_real_, NA_real_))
  mu <- sum(q * u) / sw
  mybar <- sum(q * my) / sw
  variance <- sum(q * (u - mu)^2)
  if (variance == 0) return(c(NA_real_, NA_real_))
  slope_u <- sum(q * (u - mu) * (my - mybar)) / variance
  c(as.numeric(mybar - slope_u * mu), as.numeric(slope_u / mp(h)))
}

centered_support <- function(dat, x0, fold, h) {
  keep <- dat$fold != fold
  x <- dat$x[keep]
  cluster <- dat$cluster[keep]
  q <- dat$w[keep] * (exp(-((x - x0) / h)^2 / 2) / sqrt(2 * pi))
  positive <- q > 0 & is.finite(q)
  if (!any(positive)) return(c(child_ess = 0, cluster_ess = 0, exposure_ess = 0,
                               variance_x = NA, numerical_unique = 0,
                               target_mean_distance = NA, normal_rcond = NA))
  q <- q[positive]
  x <- x[positive]
  cluster <- cluster[positive]
  q <- q / max(q)
  sw <- sum(q)
  mean_x <- sum(q * x) / sw
  ess <- function(z) sum(z)^2 / sum(z^2)
  cluster_q <- rowsum(q, match(cluster, unique(cluster)), reorder = FALSE)
  exposure_q <- rowsum(q, match(x, unique(x)), reorder = FALSE)
  u <- (x - x0) / h
  mat <- matrix(c(sum(q), sum(q * u), sum(q * u), sum(q * u * u)), 2, 2)
  c(child_ess = ess(q), cluster_ess = ess(cluster_q), exposure_ess = ess(exposure_q),
    variance_x = sum(q * (x - mean_x)^2) / sw, numerical_unique = nrow(exposure_q),
    target_mean_distance = abs(x0 - mean_x), normal_rcond = rcond(mat))
}
