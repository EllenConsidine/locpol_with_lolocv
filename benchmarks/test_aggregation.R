# Run with Rscript --vanilla path/to/test_aggregation.R. Synthetic data only.

arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "aggregation_synthetic_helpers.R"))
setup <- prepare_aggregation_test(script_dir)

result_file <- safe_results_directory(script_dir, "equivalence_v4.csv")
results <- list()
record <- function(scenario, quantity, h, reference, candidate) {
  reference <- as.double(reference)
  candidate <- as.double(candidate)
  same_length <- length(reference) == length(candidate)
  same_nonfinite <- same_length &&
    identical(is.na(reference), is.na(candidate)) &&
    identical(is.nan(reference), is.nan(candidate)) &&
    identical(is.infinite(reference), is.infinite(candidate)) &&
    identical(reference[is.infinite(reference)], candidate[is.infinite(candidate)])
  finite <- if (same_nonfinite) is.finite(reference) & is.finite(candidate) else logical()
  delta <- abs(reference[finite] - candidate[finite])
  rel <- delta / pmax(abs(reference[finite]), .Machine$double.xmin)
  passed <- same_nonfinite && all(delta <= 1e-5 + 1e-5 * abs(reference[finite]))
  results[[length(results) + 1L]] <<- data.frame(
    scenario = scenario, quantity = quantity, bandwidth = h,
    n_values = length(reference), reference_missing = sum(is.na(reference)),
    candidate_missing = sum(is.na(candidate)),
    max_abs = if (length(delta)) max(delta) else NA_real_,
    max_relative = if (length(rel)) max(rel) else NA_real_,
    passed = passed
  )
}

observe <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}

scenarios <- list(
  linear = make_synthetic_clusters(80L, 8L, signal = "linear", seed = 101L),
  smooth = make_synthetic_clusters(80L, 8L, signal = "smooth", seed = 102L),
  oscillatory = make_synthetic_clusters(80L, 8L, signal = "oscillatory", seed = 103L),
  discrete = make_synthetic_clusters(80L, 8L, exposure = "discrete", seed = 104L),
  skewed = make_synthetic_clusters(80L, 8L, exposure = "skewed", seed = 105L),
  unbalanced = make_synthetic_clusters(80L, 8L, imbalance = TRUE, seed = 106L),
  nearly_flat = make_synthetic_clusters(80L, 8L, signal = "flat", seed = 107L),
  sparse = make_synthetic_clusters(80L, 8L, exposure = "sparse", seed = 108L)
)
scenarios$unequal_cluster <- make_synthetic_clusters(40L, 3L, seed = 109L)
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

for (name in names(scenarios)) {
  dat <- scenarios[[name]]
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  gd <- grouped_as_data(g)
  cat(sprintf("%s: n=%d G=%d\n", name, g$n, g$G))
  for (h in c(0.005, 0.03, 0.15, 1)) {
    original <- observe(heldout_coefficients(dat, h, setup$dll))
    aggregate <- observe(heldout_coefficients(gd, h, setup$dll))
    expanded <- aggregate$value[g$mapping, , drop = FALSE]
    record(name, "heldout_intercept", h, original$value[, 1], expanded[, 1])
    record(name, "heldout_slope", h, original$value[, 2], expanded[, 2])
    record(name, "conditioning_warning_present", h,
           as.numeric(length(original$warnings) > 0),
           as.numeric(length(aggregate$warnings) > 0))
    ref <- observe(original_objective(dat, h))
    source_ref <- observe(source_objective(dat, h, setup$dll))
    candidate <- observe(aggregated_cv_objective(h, g, 1L, 0L))
    record(name, "registered_vs_source_objective", h, ref$value, source_ref$value)
    record(name, "corrected_cv_objective", h, ref$value, candidate$value)
    record(name, "objective_warning_present", h,
           as.numeric(length(ref$warnings) > 0),
           as.numeric(length(candidate$warnings) > 0))
  }
  ref_bw <- observe(locpol.with.lolocv::regCVBwSelC(
    dat$x, dat$y, dat$fold, 1L, weig = dat$w))
  agg_bw <- observe(regCVBwSelC_aggregated(
    dat$x, dat$y, dat$fold, 1L, weig = dat$w))
  record(name, "selected_bandwidth", NA_real_, ref_bw$value, agg_bw$value)
  record(name, "objective_at_selected_bandwidth", NA_real_,
         observe(original_objective(dat, ref_bw$value))$value,
         observe(original_objective(dat, agg_bw$value))$value)
  for (h in unique(c(ref_bw$value, agg_bw$value))) {
    ref_at_h <- observe(original_objective(dat, h))
    agg_at_h <- observe(aggregated_cv_objective(h, g, 1L, 0L))
    record(name, "objective_at_search_candidate", h, ref_at_h$value, agg_at_h$value)
    orig_at_h <- observe(heldout_coefficients(dat, h, setup$dll))
    grouped_at_h <- observe(heldout_coefficients(gd, h, setup$dll))
    expanded <- grouped_at_h$value[g$mapping, , drop = FALSE]
    record(name, "search_candidate_intercept", h, orig_at_h$value[, 1], expanded[, 1])
    record(name, "search_candidate_slope", h, orig_at_h$value[, 2], expanded[, 2])
    record(name, "search_candidate_warning_present", h,
           as.numeric(length(orig_at_h$warnings) > 0),
           as.numeric(length(grouped_at_h$warnings) > 0))
  }
  grid <- seq(min(dat$x), max(dat$x), length.out = 100L)
  ref_fit <- observe(locpol.with.lolocv::locPolSmootherC(
    dat$x, dat$y, grid, ref_bw$value, 1L, locpol.with.lolocv::gaussK,
    DET = TRUE, weig = dat$w))
  agg_fit <- observe(locpol.with.lolocv::locPolSmootherC(
    gd$x, gd$y, grid, agg_bw$value, 1L, locpol.with.lolocv::gaussK,
    DET = TRUE, weig = gd$w))
  record(name, "final_curve_intercept", NA_real_, ref_fit$value$beta0, agg_fit$value$beta0)
  record(name, "final_curve_slope", NA_real_, ref_fit$value$beta1, agg_fit$value$beta1)
  record(name, "final_determinant", NA_real_, ref_fit$value$den, agg_fit$value$den)
  agg_fixed <- observe(locpol.with.lolocv::locPolSmootherC(
    gd$x, gd$y, grid, ref_bw$value, 1L, locpol.with.lolocv::gaussK,
    DET = TRUE, weig = gd$w))
  record(name, "final_fixed_bw_intercept", ref_bw$value, ref_fit$value$beta0, agg_fixed$value$beta0)
  record(name, "final_fixed_bw_slope", ref_bw$value, ref_fit$value$beta1, agg_fixed$value$beta1)
  record(name, "final_fixed_bw_determinant", ref_bw$value, ref_fit$value$den, agg_fixed$value$den)
}

# Verify exact floating-point grouping rather than formatted-character grouping.
x <- c(1, 1 + .Machine$double.eps, 1, 1)
g <- aggregate_cv_inputs(x, c(1, 2, 3, 4), c(1L, 1L, 2L, 1L), rep(1, 4))
record("exact_keys", "group_count", NA_real_, 3, g$G)
record("exact_keys", "same_group", NA_real_, 1, as.numeric(g$mapping[1] == g$mapping[4]))
record("exact_keys", "distinct_x", NA_real_, 0, as.numeric(g$mapping[1] == g$mapping[2]))
record("exact_keys", "distinct_fold", NA_real_, 0, as.numeric(g$mapping[1] == g$mapping[3]))
bad <- function(expr) inherits(tryCatch(expr, error = identity), "error")
record("input_validation", "nonfinite_x_rejected", NA_real_, 1,
       as.numeric(bad(aggregate_cv_inputs(c(NA_real_, 1), c(1, 2), 1:2, c(1, 1)))))
record("input_validation", "nonfinite_y_rejected", NA_real_, 1,
       as.numeric(bad(aggregate_cv_inputs(c(0, 1), c(1, Inf), 1:2, c(1, 1)))))
record("input_validation", "nonfinite_weight_rejected", NA_real_, 1,
       as.numeric(bad(aggregate_cv_inputs(c(0, 1), c(1, 2), 1:2, c(1, Inf)))))
record("input_validation", "negative_weight_rejected", NA_real_, 1,
       as.numeric(bad(aggregate_cv_inputs(c(0, 1), c(1, 2), 1:2, c(-1, 1)))))
record("input_validation", "missing_fold_rejected", NA_real_, 1,
       as.numeric(bad(aggregate_cv_inputs(c(0, 1), c(1, 2), c(NA, 1), c(1, 1)))))
record("input_validation", "short_fold_rejected", NA_real_, 1,
       as.numeric(bad(aggregate_cv_inputs(c(0, 1), c(1, 2), 1, c(1, 1)))))

out <- do.call(rbind, results)
write.csv(out, result_file, row.names = FALSE)
cat("Comparisons:", nrow(out), "failures:", sum(!out$passed), "\n")
cat("Results:", result_file, "\n")
if (any(!out$passed)) {
  print(out[!out$passed, ], row.names = FALSE)
  stop("One or more numerical comparisons failed; results retained.")
}
