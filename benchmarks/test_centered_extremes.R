# Additional synthetic MPFR checks for extreme weights and partial kernel underflow.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
out_file <- file.path(out_dir, "extreme_weight_tests.csv")
if (file.exists(out_file)) stop("Refusing to overwrite previous results.")
dll <- prepare_centered()
cases <- list(
  extreme_weight_ratios = list(x = c(0, 0.25, 0.5), w = c(1e250, 1e-250, 2e-250)),
  partial_kernel_underflow = list(x = c(0, 39, 39.01), w = c(1, 1e300, 1e300)),
  exact_singular = list(x = c(0.5, 0.5, 0.5), w = c(1, 2, 0)))
records <- list()
for (name in names(cases)) {
  dat <- cases[[name]]
  dat$y <- 1 + 2 * dat$x
  hp <- centered_mpfr_fit(dat$x, dat$y, dat$w, 0, 1, 384L)
  hp256 <- centered_mpfr_fit(dat$x, dat$y, dat$w, 0, 1, 256L)
  for (scaled in c(FALSE, TRUE)) {
    fit <- centered_grid_eval(dat, 0, 1, dll$centered, scaled)
    records[[length(records) + 1L]] <- data.frame(
      case = name, mode = if (scaled) "log_scaled" else "direct", status = fit$status,
      intercept = fit$beta[1, 1], slope = fit$beta[1, 2], mpfr_intercept = hp[1],
      mpfr_slope = hp[2], mpfr_precision_pass = numeric_comparison(hp, hp256)$pass,
      solver_agrees_mpfr = numeric_comparison(hp, fit$beta[1, ])$pass)
  }
}
out <- do.call(rbind, records)
write.csv(out, out_file, row.names = FALSE)
print(out, row.names = FALSE)
if (any(!out$mpfr_precision_pass)) stop("MPFR precision check failed.")
if (!out$solver_agrees_mpfr[out$case == "extreme_weight_ratios" & out$mode == "direct"] ||
    !out$solver_agrees_mpfr[out$case == "partial_kernel_underflow" & out$mode == "log_scaled"] ||
    any(out$status[out$case == "exact_singular"] != 3L))
  stop("An expected extreme-case result failed; inspect recorded results.")
