# Preserve exact synthetic inputs and saved reference outputs for cross-platform use.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
fixture_file <- file.path(integration_dir, "synthetic_reference_fixture.rds")
if (file.exists(fixture_file)) stop("Refusing to overwrite existing reference fixture.")
prior <- file.path(script_dir, "centered_cv_results")
read_exact <- function(name, columns) {
  classes <- setNames(rep("character", length(columns)), columns)
  read.csv(file.path(prior, name), colClasses = classes, stringsAsFactors = FALSE)
}
mpfr <- read_exact("local_mpfr_precision_recheck.csv", c("bandwidth", "x"))
if (any(!mpfr$pass_384_vs_2048) || any(!mpfr$pass_1024_vs_2048))
  stop("Saved high-precision references failed their original precision checks.")
coefficients <- read_exact("heldout_group_coefficients.csv",
                           c("bandwidth", "exposure", "intercept", "slope"))
curves <- read_exact("curves.csv", c("bandwidth", "x", "intercept", "slope"))
trace <- read_exact("search_trace.csv", c("bandwidth", "objective"))
centered <- c("C_centered_child", "D_centered_group")
fixture <- list(
  description = "Synthetic inputs generated using prior documented seeds; no research data.",
  scenarios = centered_scenarios(),
  prior_searches = readRDS(file.path(prior, "full_cv_results.rds")),
  coefficients = coefficients[coefficients$implementation %in% centered, ],
  curves = curves[curves$implementation %in% centered, ],
  trace = trace[trace$implementation %in% centered, ],
  mpfr_2048 = mpfr,
  precision_note = paste("Synthetic inputs stored as binary R doubles. Bandwidths, exposures",
                         "and candidate outputs use 17-digit text; 2048-bit reference",
                         "values were saved previously as approximately 15-digit doubles."))
saveRDS(fixture, fixture_file, version = 2, compress = "xz")
cat("Created synthetic-only portable fixture:", fixture_file, "\n")
