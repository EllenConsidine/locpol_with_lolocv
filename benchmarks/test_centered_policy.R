# Focused synthetic policy and MPFR checks; no production code is modified.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
dll <- prepare_centered()
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
if (!dir.exists(out_dir) && !dir.create(out_dir)) stop("Cannot create output directory.")
out_file <- file.path(out_dir, "focused_policy_tests.csv")
if (file.exists(out_file)) stop("Refusing to overwrite previous results.")

records <- list()
record <- function(case, mode, fit, reference, expected_status) {
  cmp <- numeric_comparison(reference, fit$beta[1, ])
  records[[length(records) + 1L]] <<- data.frame(
    case = case, mode = mode, status = fit$status[1], expected_status = expected_status,
    intercept = fit$beta[1, 1], slope = fit$beta[1, 2],
    reference_intercept = reference[1], reference_slope = reference[2],
    max_abs = cmp$max_abs, max_rel = cmp$max_rel,
    pass = fit$status[1] == expected_status && cmp$pass)
}
make_data <- function(x, y, w) list(x = x, y = y, w = w, fold = seq_along(x))
lin <- make_data(c(-1, -0.5, 0, 0.5, 1), 2 + 3 * c(-1, -0.5, 0, 0.5, 1),
                 c(1, 0.3, 2, 1.5, 0.7))
for (scaled in c(FALSE, TRUE)) {
  mode <- if (scaled) "log_scaled" else "direct"
  fit <- centered_grid_eval(lin, 0.1, 0.4, dll$centered, scaled)
  hp <- centered_mpfr_fit(lin$x, lin$y, lin$w, 0.1, 0.4)
  record("well_conditioned_linear", mode, fit, hp, 0L)
  if (!numeric_comparison(hp, centered_mpfr_fit(lin$x, lin$y, lin$w, 0.1, 0.4, 384L))$pass)
    stop("MPFR precision check failed.")
  zero <- make_data(c(0, 1), c(1, 2), c(0, 0))
  record("no_positive_weight", mode, centered_grid_eval(zero, 0, 1, dll$centered, scaled),
         c(NA_real_, NA_real_), 1L)
  singular <- make_data(c(0.5, 0.5), c(1, 2), c(1, 2))
  record("exact_singularity", mode,
         centered_grid_eval(singular, 0.5, 1, dll$centered, scaled),
         c(NA_real_, NA_real_), 3L)
  extreme <- make_data(c(0, 1e-200), c(1e308, -1e308), c(1, 1))
  record("nonfinite_coefficients", mode,
         centered_grid_eval(extreme, 0, 1, dll$centered, scaled),
         c(NA_real_, NA_real_), 4L)
  x <- 1e150 + c(-3e134, -1e134, 0, 1e134, 3e134)
  shifted <- make_data(x, 2 + 3 * ((x - 1e150) / 1e135), c(1, 2, 0, 3, 0.5))
  fit <- centered_grid_eval(shifted, 1e150, 1e135, dll$centered, scaled)
  hp <- centered_mpfr_fit(shifted$x, shifted$y, shifted$w, 1e150, 1e135)
  record("extreme_exposure_and_zero_weight", mode, fit, hp, 0L)
  if (!numeric_comparison(hp, centered_mpfr_fit(shifted$x, shifted$y, shifted$w,
                                                1e150, 1e135, 384L))$pass)
    stop("Extreme MPFR precision check failed.")
}
under <- make_data(c(39, 39.01), 2 + 3 * c(39, 39.01), c(1, 2))
hp <- centered_mpfr_fit(under$x, under$y, under$w, 0, 1)
if (!numeric_comparison(hp, centered_mpfr_fit(under$x, under$y, under$w, 0, 1, 384L))$pass)
  stop("Underflow MPFR precision check failed.")
record("gaussian_all_weights_underflow", "direct",
       centered_grid_eval(under, 0, 1, dll$centered, FALSE), c(NA_real_, NA_real_), 2L)
record("gaussian_all_weights_underflow", "log_scaled",
       centered_grid_eval(under, 0, 1, dll$centered, TRUE), hp, 0L)

fold_data <- make_data(c(0, 0.2, 0.4, 0.6), 2 + 3 * c(0, 0.2, 0.4, 0.6), rep(1, 4))
cross <- centered_cv_eval(fold_data, 0.5, dll$centered)
ref <- cbind(2 + 3 * fold_data$x, rep(3, 4))
cmp <- numeric_comparison(ref, cross$beta)
records[[length(records) + 1L]] <- data.frame(
  case = "fold_exclusion_exact_linear", mode = "direct",
  status = max(cross$status), expected_status = 0L,
  intercept = NA_real_, slope = NA_real_, reference_intercept = NA_real_,
  reference_slope = NA_real_, max_abs = cmp$max_abs, max_rel = cmp$max_rel,
  pass = all(cross$status == 0L) && cmp$pass && abs(cross$score) < 1e-24)
result <- do.call(rbind, records)
write.csv(result, out_file, row.names = FALSE)
print(result, row.names = FALSE)
cat("Focused checks:", nrow(result), "failed:", sum(!result$pass), "\n")
if (any(!result$pass)) stop("Focused synthetic checks failed.")
