# Validate exact-exposure final fitting, determinants, mappings and synthetic weights.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
out <- result_directory()
result_file <- new_output(out, "final_fit_validation.csv")
fixture <- readRDS(file.path(integration_dir, "synthetic_reference_fixture.rds"))
dll <- compile_candidate()$dll
rows <- list()
compare <- function(scenario, weights, metric, h, a, b) {
  z <- numeric_comparison(a, b)
  rows[[length(rows) + 1L]] <<- data.frame(
    scenario = scenario, weights = weights, metric = metric, bandwidth = h,
    pass = z$pass, max_abs = z$max_abs, max_rel = z$max_rel,
    missing_reference = z$missing_ref, missing_candidate = z$missing_candidate)
}
for (name in names(fixture$scenarios)) {
  base <- fixture$scenarios[[name]]
  for (weight_kind in c("original", "cluster_bootstrap", "observation_bootstrap")) {
    dat <- base
    set.seed(1731L)
    if (weight_kind == "cluster_bootstrap") {
      multiplier <- rexp(length(unique(dat$cluster)))
      dat$w <- dat$w * multiplier[match(dat$cluster, unique(dat$cluster))]
    }
    if (weight_kind == "observation_bootstrap")
      dat$w <- dat$w * rexp(length(dat$w))
    g <- aggregate_exposure(dat)
    gd <- grouped_as_data(g)
    for (h in c(0.08, 0.2)) {
      xe <- seq(min(dat$x), max(dat$x), length.out = 100L)
      a <- final_eval(dat, xe, h, dll)
      b <- final_eval(gd, xe, h, dll)
      original_grid <- centered_grid_eval(dat, xe, h, dll)
      compare(name, weight_kind, "candidate_intercept_unchanged", h,
              original_grid$beta[, 1], a$beta[, 1])
      compare(name, weight_kind, "candidate_slope_unchanged", h,
              original_grid$beta[, 2], a$beta[, 2])
      compare(name, weight_kind, "intercept", h, a$beta[, 1], b$beta[, 1])
      compare(name, weight_kind, "slope", h, a$beta[, 2], b$beta[, 2])
      compare(name, weight_kind, "determinant", h, a$determinant, b$determinant)
      compare(name, weight_kind, "fit_status", h, a$status, b$status)
      compare(name, weight_kind, "determinant_status", h, a$det_status, b$det_status)
      compare(name, weight_kind, "density_normalized_original_n", h,
              sqrt(a$determinant) / (length(dat$x) * h),
              sqrt(b$determinant) / (g$n * h))
      xa <- final_eval(dat, g$x, h, dll)
      xb <- final_eval(gd, g$x, h, dll)
      child_residual <- dat$y - xa$beta[g$mapping, 1]
      group_residual_expanded <- dat$y - xb$beta[g$mapping, 1]
      compare(name, weight_kind, "original_child_residuals", h,
              child_residual, group_residual_expanded)
      compare(name, weight_kind, "residual_weighted_squares", h,
              sum(dat$w * group_residual_expanded^2),
              g$A + sum(g$weig * (g$y - xb$beta[, 1])^2))
      interp_a <- stats::approx(xe, a$beta[, 1], xout = dat$x)$y
      interp_b <- stats::approx(xe, b$beta[, 1], xout = dat$x)$y
      compare(name, weight_kind, "pipeline_interpolated_residuals", h,
              dat$y - interp_a, dat$y - interp_b)
      if (h == 0.2) {
        direct_det <- vapply(xe, function(x0) {
          u <- (dat$x - x0) / h
          q <- dat$w * (exp(-u * u / 2) / sqrt(2 * pi))
          mat <- crossprod(cbind(sqrt(q), sqrt(q) * u))
          if (rcond(mat) < 1e-8) return(NA_real_)
          det(mat)
        }, numeric(1))
        keep <- is.finite(direct_det)
        if (!any(keep)) stop("No well-conditioned independent determinant checks.")
        compare(name, weight_kind, "independent_normal_matrix_determinant", h,
                direct_det[keep], a$determinant[keep])
      }
    }
  }
}
linear <- list(x = c(0, 1), y = c(1, 2), w = c(0, 0))
case_zero <- final_eval(linear, 0, 1, dll)
case_under <- final_eval(list(x = c(39, 39.01), y = c(1, 2), w = c(1, 1)), 0, 1, dll)
case_singular <- final_eval(list(x = c(0.5, 0.5), y = c(1, 2), w = c(1, 2)), 0, 1, dll)
case_nonfinite <- final_eval(list(x = c(0, 1e-200), y = c(1e308, -1e308),
                                 w = c(1, 1)), 0, 1, dll)
compare("policy", "synthetic", "four_failure_statuses", 1,
        1:4, c(case_zero$status, case_under$status, case_singular$status, case_nonfinite$status))
det_overflow <- final_eval(list(x = c(0, 1), y = c(1, 2), w = c(1e200, 1e200)), 0, 1, dll)
compare("policy", "synthetic", "separate_determinant_overflow_status", 1,
        c(0L, 4L), c(det_overflow$status, det_overflow$det_status))
linear_x <- c(-1, -0.5, 0, 0.5, 1)
linear_fit <- final_eval(list(x = linear_x, y = 2 + 3 * linear_x,
                              w = c(1, 0.3, 2, 1.5, 0.7)), c(-0.2, 0.1, 0.7), 0.4, dll)
compare("policy", "synthetic", "exact_linear_intercept", 0.4,
        2 + 3 * c(-0.2, 0.1, 0.7), linear_fit$beta[, 1])
compare("policy", "synthetic", "exact_linear_original_scale_slope", 0.4,
        rep(3, 3), linear_fit$beta[, 2])
results <- do.call(rbind, rows)
write.csv(results, result_file, row.names = FALSE)
cat("Final-fit checks:", nrow(results), "failed:", sum(!results$pass), "\n")
if (any(!results$pass)) stop("Final-fit validation differences recorded in ", result_file)
