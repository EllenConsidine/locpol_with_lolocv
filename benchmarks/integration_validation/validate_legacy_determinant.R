# Optional synthetic comparison with the installed legacy package.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
if (!requireNamespace("locpol.with.lolocv", quietly = TRUE))
  stop("The optional legacy comparison requires locpol.with.lolocv.")
out <- result_directory()
file <- new_output(out, "legacy_determinant_validation.csv")
fixture <- readRDS(file.path(integration_dir, "synthetic_reference_fixture.rds"))
dll <- compile_candidate()$dll
rows <- list()
for (name in names(fixture$scenarios)) {
  dat <- fixture$scenarios[[name]]
  h <- 0.2
  xe <- seq(min(dat$x), max(dat$x), length.out = 100L)
  centered <- final_eval(dat, xe, h, dll)
  legacy <- capture_warnings(locpol.with.lolocv::locPolSmootherC(
    dat$x, dat$y, xe, h, 1L, locpol.with.lolocv::gaussK, DET = TRUE, weig = dat$w))
  keep <- is.finite(legacy$value$den) & is.finite(centered$determinant)
  if (!any(keep)) stop("No comparable legacy determinants in ", name)
  for (metric in c("determinant", "normalized_density")) {
    a <- legacy$value$den[keep]
    b <- centered$determinant[keep]
    if (metric == "normalized_density") {
      a <- sqrt(a) / (length(dat$x) * h)
      b <- sqrt(b) / (length(dat$x) * h)
    }
    z <- numeric_comparison(a, b)
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = name, metric = metric, bandwidth = h, compared = sum(keep),
      legacy_missing = sum(!is.finite(legacy$value$den)), warnings = length(legacy$warnings),
      pass = z$pass, max_abs = z$max_abs, max_rel = z$max_rel)
  }
}
result <- do.call(rbind, rows)
write.csv(result, file, row.names = FALSE)
cat("Legacy determinant checks:", nrow(result), "failed:", sum(!result$pass), "\n")
if (any(!result$pass)) stop("Legacy determinant differences recorded in ", file)
