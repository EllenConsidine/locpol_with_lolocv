# Increase MPFR precision for the extreme-underflow examples until agreement.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
out_file <- file.path(out_dir, "underflow_mpfr_precision_ladder.csv")
if (file.exists(out_file)) stop("Refusing to overwrite previous diagnostics.")
examples <- read.csv(file.path(out_dir, "additional_underflow_examples.csv"))
dat <- centered_scenarios()$skewed
records <- list()
for (i in seq_len(nrow(examples))) {
  p <- examples[i, ]
  keep <- dat$fold != p$fold
  previous <- NULL
  for (bits in c(256L, 384L, 512L, 1024L, 2048L, 4096L, 8192L)) {
    fit <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], p$exposure,
                             p$bandwidth, bits)
    pass <- if (is.null(previous)) NA else numeric_comparison(previous, fit)$pass
    records[[length(records) + 1L]] <- data.frame(
      example = i, bandwidth = sprintf("%.17g", p$bandwidth),
      exposure = sprintf("%.17g", p$exposure), fold = p$fold, bits = bits,
      intercept = fit[1], slope = fit[2], agrees_previous = pass)
    previous <- fit
  }
}
out <- do.call(rbind, records)
write.csv(out, out_file, row.names = FALSE)
print(out, row.names = FALSE, digits = 12)
