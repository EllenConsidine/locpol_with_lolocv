# Synthetic-only numerical diagnosis. Requires Rmpfr, the installed
# locpol.with.lolocv package, and an R C toolchain.

arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "aggregation_synthetic_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
setup <- prepare_aggregation_test(script_dir)
output_dir <- Sys.getenv("LLKR_STABILITY_RESULTS_DIR")
if (!nzchar(output_dir)) output_dir <- file.path(script_dir, "numerical_stability_results")
if (dir.exists(output_dir)) stop("Results directory already exists; choose a fresh path.")
if (!dir.create(output_dir)) stop("Could not create results directory.")

observe <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}

# Diagnostic solvers use the same double-precision Gaussian weights. Their
# zero-variance checks only identify a noncomputable solution; they are not
# the C routine's condition warning policy and must not be used in production.
centered_fit <- function(x, y, w, x0, h) {
  u <- (x - x0) / h
  q <- w * dnorm(u)
  scale <- max(q)
  if (!is.finite(scale) || scale == 0) return(c(intercept = NA_real_, slope = NA_real_))
  q <- q / scale
  qsum <- sum(q)
  mu <- sum(q * u) / qsum
  ymean <- sum(q * y) / qsum
  du <- u - mu
  variance <- sum(q * du * du)
  if (!is.finite(variance) || variance == 0) return(c(intercept = NA_real_, slope = NA_real_))
  slope_u <- sum(q * du * (y - ymean)) / variance
  c(intercept = ymean - slope_u * mu, slope = slope_u / h)
}

online_fit <- function(x, y, w, x0, h) {
  u <- (x - x0) / h
  q <- w * dnorm(u)
  scale <- max(q)
  if (!is.finite(scale) || scale == 0) return(c(intercept = NA_real_, slope = NA_real_))
  q <- q / scale
  sw <- mu <- my <- variance <- covariance <- 0
  for (i in seq_along(q)) {
    if (q[i] == 0) next
    sw_new <- sw + q[i]
    dx <- u[i] - mu
    dy <- y[i] - my
    mu_new <- mu + q[i] / sw_new * dx
    my_new <- my + q[i] / sw_new * dy
    variance <- variance + q[i] * dx * (u[i] - mu_new)
    covariance <- covariance + q[i] * dx * (y[i] - my_new)
    sw <- sw_new
    mu <- mu_new
    my <- my_new
  }
  if (!is.finite(variance) || variance <= 0) return(c(intercept = NA_real_, slope = NA_real_))
  slope_u <- covariance / variance
  c(intercept = my - slope_u * mu, slope = slope_u / h)
}

online_pairmerge_fit <- function(x, y, w, x0, h) {
  u <- (x - x0) / h
  q <- w * dnorm(u)
  scale <- max(q)
  if (!is.finite(scale) || scale == 0) return(c(intercept = NA_real_, slope = NA_real_))
  q <- q / scale
  sw <- mu <- my <- variance <- covariance <- 0
  for (i in seq_along(q)) {
    if (q[i] == 0) next
    sw_new <- sw + q[i]
    dx <- u[i] - mu
    dy <- y[i] - my
    factor <- (sw / sw_new) * q[i]
    variance <- variance + factor * dx * dx
    covariance <- covariance + factor * dx * dy
    mu <- mu + q[i] / sw_new * dx
    my <- my + q[i] / sw_new * dy
    sw <- sw_new
  }
  if (!is.finite(variance) || variance <= 0) return(c(intercept = NA_real_, slope = NA_real_))
  slope_u <- covariance / variance
  c(intercept = my - slope_u * mu, slope = slope_u / h)
}

weighted_qr <- function(x, y, w, x0, h) {
  u <- (x - x0) / h
  q <- w * dnorm(u)
  scale <- max(q)
  if (!is.finite(scale) || scale == 0) {
    return(list(coef = c(NA_real_, NA_real_), status = "zero weight"))
  }
  root <- sqrt(q / scale)
  design <- cbind(root, root * u)
  fit <- tryCatch(qr.coef(qr(design, LAPACK = TRUE), root * y),
                  error = function(e) e)
  if (inherits(fit, "error")) {
    return(list(coef = c(NA_real_, NA_real_), status = conditionMessage(fit)))
  }
  list(coef = c(fit[1], fit[2] / h), status = "ok")
}

mpfr_fit <- function(x, y, w, x0, h, precision = 256L, kernel = "exact") {
  mp <- function(z) Rmpfr::mpfr(z, precBits = precision)
  mx <- mp(x)
  my <- mp(y)
  mh <- mp(h)
  u <- (mx - mp(x0)) / mh
  q <- if (kernel == "exact") mp(w) * exp(-u * u / 2) else
    mp(w * dnorm((x - x0) / h))
  sw <- sum(q)
  if (sw == 0) return(c(intercept = NA_real_, slope = NA_real_))
  mu <- sum(q * u) / sw
  mybar <- sum(q * my) / sw
  variance <- sum(q * (u - mu)^2)
  if (variance == 0) return(c(intercept = NA_real_, slope = NA_real_))
  slope_u <- sum(q * (u - mu) * (my - mybar)) / variance
  c(intercept = as.numeric(mybar - slope_u * mu),
    slope = as.numeric(slope_u / mh))
}

local_support <- function(d, x0, fold, h) {
  keep <- d$fold != fold
  x <- d$x[keep]
  u <- (x - x0) / h
  q <- d$w[keep] * dnorm(u)
  scale <- max(q)
  if (scale == 0 || !is.finite(scale)) {
    return(c(rcond = NA, variance_x = NA, ess = 0, unique_positive_x = 0,
             effective_x = 0, exposure_ess = 0, positive_rows = 0))
  }
  q <- q / scale
  sw <- sum(q)
  mu <- sum(q * u) / sw
  variance_x <- sum(q * (u - mu)^2) / sw * h^2
  ess <- sw^2 / sum(q^2)
  positive <- q > 0
  by_x <- rowsum(q[positive], match(x[positive], unique(x[positive])), reorder = FALSE)
  matrix_u <- matrix(c(sum(q), sum(q * u), sum(q * u), sum(q * u^2)), 2, 2)
  c(rcond = rcond(matrix_u), variance_x = variance_x, ess = ess,
    unique_positive_x = nrow(by_x), effective_x = sum(by_x / sw >= 1e-12),
    exposure_ess = sw^2 / sum(by_x^2),
    positive_rows = sum(positive))
}

# Basic correctness checks for independent solvers on exact linear synthetic data.
check_x <- c(-1, -0.5, 0, 0.5, 1)
check_y <- 2 + 3 * check_x
check_w <- c(1, 0.3, 2, 1.5, 0.7)
for (fit in list(centered_fit(check_x, check_y, check_w, 0.1, 0.4),
                 online_fit(check_x, check_y, check_w, 0.1, 0.4),
                 online_pairmerge_fit(check_x, check_y, check_w, 0.1, 0.4),
                 weighted_qr(check_x, check_y, check_w, 0.1, 0.4)$coef,
                 mpfr_fit(check_x, check_y, check_w, 0.1, 0.4))) {
  if (any(abs(fit - c(2.3, 3)) > 1e-12)) stop("Independent solver sanity check failed.")
}
singular_x <- rep(0.5, 4)
for (fit in list(centered_fit(singular_x, 1:4, rep(1, 4), 0.5, 0.1),
                 online_fit(singular_x, 1:4, rep(1, 4), 0.5, 0.1),
                 online_pairmerge_fit(singular_x, 1:4, rep(1, 4), 0.5, 0.1),
                 mpfr_fit(singular_x, 1:4, rep(1, 4), 0.5, 0.1))) {
  if (any(!is.na(fit))) stop("Singular-design sanity check failed.")
}

cases <- list(
  linear = make_synthetic_clusters(80L, 8L, signal = "linear", seed = 101L),
  oscillatory = make_synthetic_clusters(80L, 8L, signal = "oscillatory", seed = 103L),
  unbalanced = make_synthetic_clusters(80L, 8L, imbalance = TRUE, seed = 106L),
  unequal_cluster = make_synthetic_clusters(40L, 3L, seed = 109L),
  skewed = make_synthetic_clusters(80L, 8L, exposure = "skewed", seed = 105L)
)
large <- cases$unequal_cluster
extra <- rep(which(large$cluster == large$cluster[1])[1], 350L)
for (field in c("x", "y", "w", "fold", "cluster"))
  large[[field]] <- c(large[[field]], large[[field]][extra])
set.seed(110L)
large$y[(length(large$y) - length(extra) + 1L):length(large$y)] <- rnorm(length(extra))
cases$unequal_cluster <- large
skew <- cases$skewed
skew_groups <- aggregate_cv_inputs(skew$x, skew$y, skew$fold, skew$w)
ref_search <- observe(optimise(function(h) original_objective(skew, h), c(0.0005, 1.5)))
agg_search <- observe(optimise(function(h) aggregated_cv_objective(h, skew_groups, 1L, 0L),
                               c(0.0005, 1.5)))
skew_bandwidths <- c(ref_search$value$minimum, agg_search$value$minimum)
write.csv(data.frame(method = c("original", "aggregated"),
                     bandwidth_17_digits = sprintf("%.17g", skew_bandwidths),
                     objective = c(ref_search$value$objective, agg_search$value$objective),
                     warnings = c(length(ref_search$warnings), length(agg_search$warnings))),
          file.path(output_dir, "selected_bandwidths.csv"), row.names = FALSE)
cat("Skewed search warning counts:", length(ref_search$warnings), length(agg_search$warnings), "\n")

rows <- list()
for (scenario in names(cases)) {
  dat <- cases[[scenario]]
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  grouped <- grouped_as_data(g)
  hs <- if (scenario == "skewed") skew_bandwidths else 0.005
  for (h in hs) {
    original <- observe(heldout_coefficients(dat, h, setup$dll))
    aggregated <- observe(heldout_coefficients(grouped, h, setup$dll))
    expanded <- aggregated$value[g$mapping, , drop = FALSE]
    error <- abs(original$value - expanded) > 1e-5 + 1e-5 * abs(original$value)
    error[is.na(error)] <- FALSE
    fail_rows <- which(error[, 1] | error[, 2])
    fail_groups <- unique(g$mapping[fail_rows])
    missing_groups <- unique(g$mapping[which(is.na(original$value[, 1]) |
                                               is.na(expanded[, 1]))])
    groups <- unique(c(fail_groups, missing_groups))
    cat(scenario, "h=", h, "failing_groups=", length(fail_groups),
        "missing_groups=", length(missing_groups), "\n")
    for (group in groups) {
      idx <- which(g$mapping == group)[1L]
      x0 <- dat$x[idx]
      fold <- dat$fold[idx]
      child <- dat$fold != fold
      grp <- grouped$fold != fold
      hp <- mpfr_fit(dat$x[child], dat$y[child], dat$w[child], x0, h)
      hp384 <- mpfr_fit(dat$x[child], dat$y[child], dat$w[child], x0, h, 384L)
      hp_double_kernel <- mpfr_fit(dat$x[child], dat$y[child], dat$w[child], x0, h,
                                   kernel = "double")
      hp_grouped <- mpfr_fit(grouped$x[grp], grouped$y[grp], grouped$w[grp], x0, h)
      qr_child <- weighted_qr(dat$x[child], dat$y[child], dat$w[child], x0, h)
      qr_group <- weighted_qr(grouped$x[grp], grouped$y[grp], grouped$w[grp], x0, h)
      fits <- list(
        original_C_child = original$value[idx, ],
        original_C_grouped = expanded[idx, ],
        centered_child = centered_fit(dat$x[child], dat$y[child], dat$w[child], x0, h),
        centered_grouped = centered_fit(grouped$x[grp], grouped$y[grp], grouped$w[grp], x0, h),
        online_child = online_fit(dat$x[child], dat$y[child], dat$w[child], x0, h),
        online_grouped = online_fit(grouped$x[grp], grouped$y[grp], grouped$w[grp], x0, h),
        pairmerge_child = online_pairmerge_fit(dat$x[child], dat$y[child], dat$w[child], x0, h),
        pairmerge_grouped = online_pairmerge_fit(grouped$x[grp], grouped$y[grp], grouped$w[grp], x0, h),
        qr_child = qr_child$coef, qr_grouped = qr_group$coef,
        mpfr_child_384 = hp384, mpfr_double_kernel_child = hp_double_kernel,
        mpfr_grouped = hp_grouped
      )
      support <- local_support(dat, x0, fold, h)
      for (method in names(fits)) {
        fit <- fits[[method]]
        status <- if (method == "qr_child") qr_child$status else
          if (method == "qr_grouped") qr_group$status else
            if (any(!is.finite(fit))) "non-finite" else "ok"
        delta <- abs(fit - hp)
        rows[[length(rows) + 1L]] <- data.frame(
          scenario = scenario, bandwidth = h, group = group, target_row = idx,
          system_category = if (group %in% fail_groups) "coefficient_mismatch" else "missing_fit",
          bandwidth_17_digits = sprintf("%.17g", h),
          target_x = x0, target_x_17_digits = sprintf("%.17g", x0),
          fold = fold, method = method, status = status,
          intercept = fit[1], slope = fit[2], mpfr_intercept = hp[1], mpfr_slope = hp[2],
          intercept_abs_error = delta[1], slope_abs_error = delta[2],
          intercept_agrees = is.finite(delta[1]) && delta[1] <= 1e-5 + 1e-5 * abs(hp[1]),
          slope_agrees = is.finite(delta[2]) && delta[2] <= 1e-5 + 1e-5 * abs(hp[2]),
          rcond_normal = support["rcond"], weighted_variance_x = support["variance_x"],
          effective_sample_size = support["ess"], positive_rows = support["positive_rows"],
          positive_unique_exposures = support["unique_positive_x"],
          effective_exposures_1e_12 = support["effective_x"],
          exposure_effective_sample_size = support["exposure_ess"],
          child_conditioning_warnings = length(original$warnings),
          grouped_conditioning_warnings = length(aggregated$warnings))
      }
    }
  }
}
diagnostics <- do.call(rbind, rows)
write.csv(diagnostics, file.path(output_dir, "local_systems.csv"), row.names = FALSE)

# Compare both original objective implementations on a fine grid around the
# previously selected skewed-example bandwidths. Missing scores remain missing.
dat <- cases$skewed
g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
bandwidths <- seq(min(skew_bandwidths) - 0.0004,
                  max(skew_bandwidths) + 0.0004, length.out = 81L)
scores <- do.call(rbind, lapply(bandwidths, function(h) {
  a <- observe(original_objective(dat, h))
  b <- observe(aggregated_cv_objective(h, g, 1L, 0L))
  data.frame(bandwidth = h, original = a$value, aggregated = b$value,
             original_warnings = length(a$warnings), aggregated_warnings = length(b$warnings))
}))
write.csv(scores, file.path(output_dir, "objective_near_selected.csv"), row.names = FALSE)
svg(file.path(output_dir, "objective_near_selected.svg"), width = 9, height = 5)
plot(scores$bandwidth, scores$original, type = "b", pch = 16, cex = 0.35,
     col = "blue", xlab = "Bandwidth", ylab = "Weighted CV objective",
     ylim = range(c(scores$original, scores$aggregated), finite = TRUE),
     main = "Synthetic skewed exposure: missing scores shown as gaps")
lines(scores$bandwidth, scores$aggregated, type = "b", pch = 16, cex = 0.35, col = "red")
abline(v = skew_bandwidths[1], col = "blue", lty = 2)
abline(v = skew_bandwidths[2], col = "red", lty = 2)
legend("topright", c("Original", "Aggregated"), col = c("blue", "red"), lty = 1, bty = "n")
dev.off()

grid <- seq(min(dat$x), max(dat$x), length.out = 100L)
curves <- data.frame(x = grid, true_curve = sin(2 * pi * grid))
for (i in seq_along(skew_bandwidths)) {
  h <- skew_bandwidths[i]
  a <- observe(locpol.with.lolocv::locPolSmootherC(
    dat$x, dat$y, grid, h, 1L, locpol.with.lolocv::gaussK, weig = dat$w))
  b <- observe(locpol.with.lolocv::locPolSmootherC(
    g$x, g$y, grid, h, 1L, locpol.with.lolocv::gaussK, weig = g$weig))
  curves[[paste0("original_", i)]] <- a$value$beta0
  curves[[paste0("aggregated_", i)]] <- b$value$beta0
  cat("Final fit", i, "warning counts:", length(a$warnings), length(b$warnings), "\n")
}
write.csv(curves, file.path(output_dir, "fitted_curves.csv"), row.names = FALSE)
svg(file.path(output_dir, "fitted_curves.svg"), width = 9, height = 5)
plot(curves$x, curves$true_curve, type = "l", lwd = 2, col = "black",
     ylim = range(curves[, -1], finite = TRUE), xlab = "Exposure", ylab = "Response",
     main = "Synthetic skewed exposure: final curves")
lines(curves$x, curves$original_1, col = "blue", lwd = 2)
lines(curves$x, curves$aggregated_2, col = "red", lwd = 2, lty = 2)
legend("bottomleft", c("True curve", "Original at original bandwidth",
                       "Aggregated at aggregated bandwidth"),
       col = c("black", "blue", "red"), lty = c(1, 1, 2), bty = "n")
dev.off()
cat("Diagnostics rows:", nrow(diagnostics), "\nResults:", output_dir, "\n")
