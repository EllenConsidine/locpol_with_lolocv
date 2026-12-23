# Additional precision convergence checks for all discrepant sampled systems.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
out_file <- file.path(out_dir, "local_mpfr_precision_recheck.csv")
if (file.exists(out_file)) stop("Refusing to overwrite previous diagnostics.")
prior <- readRDS(file.path(out_dir, "local_diagnostics.rds"))
scenarios <- centered_scenarios()
rows <- vector("list", nrow(prior))
for (i in seq_len(nrow(prior))) {
  p <- prior[i, ]
  dat <- scenarios[[p$scenario]]
  keep <- dat$fold != p$fold
  ref1024 <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], p$x,
                               p$bandwidth, 1024L)
  ref2048 <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], p$x,
                               p$bandwidth, 2048L)
  row <- data.frame(scenario = p$scenario, bandwidth = sprintf("%.17g", p$bandwidth),
                    x = sprintf("%.17g", p$x), fold = p$fold,
                    mpfr_1024_intercept = ref1024[1], mpfr_1024_slope = ref1024[2],
                    mpfr_2048_intercept = ref2048[1], mpfr_2048_slope = ref2048[2],
                    pass_384_vs_2048 = numeric_comparison(
                      c(p$mpfr_intercept, p$mpfr_slope), ref2048)$pass,
                    pass_1024_vs_2048 = numeric_comparison(ref1024, ref2048)$pass)
  for (id in c("A", "B", "C", "D"))
    row[[paste0(id, "_pass_2048")]] <- numeric_comparison(
      ref2048, c(p[[paste0(id, "_intercept")]], p[[paste0(id, "_slope")]]))$pass
  rows[[i]] <- row
}
out <- do.call(rbind, rows)
write.csv(out, out_file, row.names = FALSE)
cat("384 vs 2048 passes:", sum(out$pass_384_vs_2048), "/", nrow(out),
    "; 1024 vs 2048 passes:", sum(out$pass_1024_vs_2048), "/", nrow(out), "\n")
