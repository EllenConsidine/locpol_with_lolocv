# MPFR and support diagnostics for every discrepant sampled local system.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
if (!requireNamespace("Rmpfr", quietly = TRUE)) stop("Rmpfr is required.")
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
source_file <- file.path(out_dir, "full_cv_results.rds")
out_file <- file.path(out_dir, "local_diagnostics.csv")
if (!file.exists(source_file)) stop("Run centered_full_cv.R first.")
if (file.exists(out_file)) stop("Refusing to overwrite previous diagnostics.")
results <- readRDS(source_file)
problems <- results$problems
scenarios <- centered_scenarios()
dll <- prepare_centered()
qr_fit <- function(x, y, w, x0, h) {
  u <- (x - x0) / h
  q <- w * (exp(-u * u / 2) / sqrt(2 * pi))
  if (!any(q > 0) || length(unique(x[q > 0])) < 2)
    return(list(beta = c(NA_real_, NA_real_), message = "insufficient numerical support"))
  root <- sqrt(q / max(q))
  result <- tryCatch(qr.coef(qr(cbind(root, root * u), LAPACK = TRUE), root * y),
                     error = function(e) e)
  if (inherits(result, "error"))
    return(list(beta = c(NA_real_, NA_real_), message = conditionMessage(result)))
  list(beta = c(result[1], result[2] / h), message = "")
}
records <- vector("list", nrow(problems))
for (i in seq_len(nrow(problems))) {
  p <- problems[i, ]
  dat <- scenarios[[p$scenario]]
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  gd <- grouped_as_data(g)
  keep <- dat$fold != p$fold
  keep_g <- gd$fold != p$fold
  h <- p$bandwidth
  x0 <- p$x
  hp <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], x0, h, 256L)
  hp384 <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], x0, h, 384L)
  hp_direct <- centered_mpfr_fit(dat$x[keep], dat$y[keep], dat$w[keep], x0, h, 384L,
                                 kernel = "direct")
  hp_group <- centered_mpfr_fit(gd$x[keep_g], gd$y[keep_g], gd$w[keep_g], x0, h, 384L)
  qr <- qr_fit(dat$x[keep], dat$y[keep], dat$w[keep], x0, h)
  qr_g <- qr_fit(gd$x[keep_g], gd$y[keep_g], gd$w[keep_g], x0, h)
  scaled <- centered_grid_eval(list(x = dat$x[keep], y = dat$y[keep], w = dat$w[keep]),
                               x0, h, dll$centered, TRUE)
  support <- centered_support(dat, x0, p$fold, h)
  row <- data.frame(p, mpfr_intercept = hp384[1], mpfr_slope = hp384[2],
                    mpfr_256_intercept = hp[1], mpfr_256_slope = hp[2],
                    mpfr_direct_intercept = hp_direct[1], mpfr_direct_slope = hp_direct[2],
                    mpfr_group_intercept = hp_group[1], mpfr_group_slope = hp_group[2],
                    mpfr_precision_pass = numeric_comparison(hp384, hp)$pass,
                    qr_intercept = qr$beta[1], qr_slope = qr$beta[2], qr_message = qr$message,
                    qr_group_intercept = qr_g$beta[1], qr_group_slope = qr_g$beta[2],
                    qr_group_message = qr_g$message,
                    scaled_intercept = scaled$beta[1, 1], scaled_slope = scaled$beta[1, 2],
                    scaled_status = scaled$status[1], as.list(support), check.names = FALSE)
  for (id in c("A", "B", "C", "D")) {
    val <- c(p[[paste0(id, "_intercept")]], p[[paste0(id, "_slope")]])
    row[[paste0(id, "_intercept_pass_mpfr")]] <- numeric_comparison(hp384[1], val[1])$pass
    row[[paste0(id, "_slope_pass_mpfr")]] <- numeric_comparison(hp384[2], val[2])$pass
  }
  records[[i]] <- row
  if (i %% 50L == 0L) cat("Diagnosed", i, "of", nrow(problems), "local systems\n")
}
out <- if (length(records)) do.call(rbind, records) else data.frame()
write.csv(out, out_file, row.names = FALSE, na = "NA")
saveRDS(out, file.path(out_dir, "local_diagnostics.rds"))
cat("Diagnosed", nrow(out), "local systems; MPFR precision failures:",
    sum(!out$mpfr_precision_pass), "\n")
