# Curve, grid, and Gaussian-underflow diagnostics on the synthetic skew case.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
outputs <- c("additional_curve_comparisons.csv", "additional_skew_grid_diagnostics.csv",
             "additional_underflow_status_counts.csv", "additional_underflow_examples.csv")
if (any(file.exists(file.path(out_dir, outputs)))) stop("Refusing to overwrite previous diagnostics.")
curves <- read.csv(file.path(out_dir, "curves.csv"), stringsAsFactors = FALSE)
grids <- read.csv(file.path(out_dir, "skew_objectives.csv"), stringsAsFactors = FALSE)
pairings <- list(c("A_original_child", "B_original_group"),
                 c("C_centered_child", "D_centered_group"),
                 c("A_original_child", "C_centered_child"),
                 c("B_original_group", "D_centered_group"))
comparisons <- list()
for (scenario in unique(curves$scenario)) for (kind in unique(curves$bandwidth_type))
  for (pair in pairings) {
    a <- curves[curves$scenario == scenario & curves$bandwidth_type == kind &
                  curves$implementation == pair[1], ]
    b <- curves[curves$scenario == scenario & curves$bandwidth_type == kind &
                  curves$implementation == pair[2], ]
    if (!identical(a$x, b$x)) stop("Curve evaluation grids differ.")
    for (metric in c("intercept", "slope")) {
      cmp <- numeric_comparison(a[[metric]], b[[metric]])
      comparisons[[length(comparisons) + 1L]] <- data.frame(
        scenario = scenario, bandwidth_type = kind, reference = pair[1], candidate = pair[2],
        metric = metric, pass = cmp$pass, max_abs = cmp$max_abs, max_rel = cmp$max_rel,
        missing_reference = cmp$missing_ref, missing_candidate = cmp$missing_candidate)
    }
  }
write.csv(do.call(rbind, comparisons), file.path(out_dir, outputs[1]), row.names = FALSE)
grid_summary <- list()
for (kind in unique(grids$grid)) for (id in unique(grids$implementation)) {
  z <- grids[grids$grid == kind & grids$implementation == id, ]
  y <- z$objective
  finite <- is.finite(y)
  mids <- seq.int(2L, length(y) - 1L)
  mins <- mids[finite[mids - 1L] & finite[mids] & finite[mids + 1L] &
                 y[mids] < y[mids - 1L] & y[mids] < y[mids + 1L]]
  best <- if (any(finite)) which.min(replace(y, !finite, Inf)) else NA_integer_
  grid_summary[[length(grid_summary) + 1L]] <- data.frame(
    grid = kind, implementation = id, points = length(y), nonfinite = sum(!finite),
    local_minima_with_finite_neighbors = length(mins),
    local_minima_bandwidths = paste(sprintf("%.17g", z$bandwidth[mins]), collapse = ";"),
    grid_min_bandwidth = z$bandwidth[best], grid_min_objective = y[best])
}
write.csv(do.call(rbind, grid_summary), file.path(out_dir, outputs[2]), row.names = FALSE)

dat <- centered_scenarios()$skewed
dll <- prepare_centered()
g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
gd <- grouped_as_data(g)
counts <- examples <- list()
for (h in c(0.0005, 0.005, 0.01, 0.02, 0.03)) {
  child_direct <- centered_cv_eval(dat, h, dll$centered)
  child_scaled <- centered_cv_eval(dat, h, dll$centered, TRUE)
  group_direct <- centered_cv_eval(gd, h, dll$centered)
  group_scaled <- centered_cv_eval(gd, h, dll$centered, TRUE)
  for (setting in c("child_direct", "child_scaled", "group_direct", "group_scaled")) {
    fit <- get(setting)
    for (status in 0:4) counts[[length(counts) + 1L]] <- data.frame(
      bandwidth = sprintf("%.17g", h), setting = setting, status = status,
      count = sum(fit$status == status), score = sprintf("%.17g", fit$score))
  }
  first <- match(seq_len(g$G), g$mapping)
  for (status in intersect(c(2L, 3L), unique(child_direct$status))) {
    k <- first[which(child_direct$status[first] == status)[1]]
    keep <- dat$fold != dat$fold[k] & dat$w > 0
    hp <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], dat$x[k], h, 384L)
    hp256 <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], dat$x[k], h, 256L)
    support <- centered_support(dat, dat$x[k], dat$fold[k], h)
    examples[[length(examples) + 1L]] <- data.frame(
      bandwidth = sprintf("%.17g", h), exposure = sprintf("%.17g", dat$x[k]),
      fold = dat$fold[k], direct_status = child_direct$status[k],
      scaled_status = child_scaled$status[k],
      positive_training_exposures = length(unique(dat$x[keep])),
      mpfr_intercept = hp[1], mpfr_slope = hp[2],
      mpfr_precision_pass = numeric_comparison(hp, hp256)$pass,
      scaled_intercept = child_scaled$beta[k, 1], scaled_slope = child_scaled$beta[k, 2],
      as.list(support))
  }
}
write.csv(do.call(rbind, counts), file.path(out_dir, outputs[3]), row.names = FALSE)
write.csv(do.call(rbind, examples), file.path(out_dir, outputs[4]), row.names = FALSE)
cat("Wrote curve, grid and underflow diagnostics.\n")
