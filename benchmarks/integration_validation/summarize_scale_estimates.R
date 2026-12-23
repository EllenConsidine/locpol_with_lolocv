# Recover explicit conservative search estimates from the measured candidate rows.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
out <- result_directory()
file <- new_output(out, "scale_runtime_estimates.csv")
data <- read.csv(file.path(out, "scale_benchmark.csv"))
estimate <- ifelse(is.finite(data$candidate_seconds_mean),
                   pmax(data$candidate_seconds_mean, 0.001) * 20 * 1.5, NA_real_)
write.csv(data.frame(design = data$design, requested_G = data$requested_G,
                     measured_candidate_seconds = data$candidate_seconds_mean,
                     extrapolated_candidate_seconds = data$projected_candidate_seconds,
                     projected_search_seconds_with_safety_factor = estimate,
                     measured_search_seconds = data$search_seconds,
                     search_status = data$search_status),
          file, row.names = FALSE)
