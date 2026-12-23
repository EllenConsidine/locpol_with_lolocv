# Compare numeric-type characteristics with the prior Windows research run.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
out <- result_directory()
file <- new_output(out, "platform_differences.csv")
lines <- readLines(file.path(out, "platform_metadata.txt"))
reference <- c(double_bytes = 8L, double_mantissa_bits = 53L, double_min_exp = -1021L,
               double_max_exp = 1024L, long_double_bytes = 16L,
               long_double_mantissa_bits = 64L, long_double_min_exp = -16381L,
               long_double_max_exp = 16384L, double_has_subnormal = 1L,
               long_double_has_subnormal = 1L, radix = 2L)
current <- vapply(names(reference), function(key) {
  found <- grep(paste0("^", key, ": "), lines, value = TRUE)
  if (length(found) != 1L) stop("Missing platform metadata for ", key)
  as.integer(sub(paste0("^", key, ": "), "", found))
}, integer(1))
result <- data.frame(characteristic = names(reference), reference_windows = unname(reference),
                     current = unname(current), differs = unname(current != reference))
write.csv(result, file, row.names = FALSE)
cat("Numeric platform characteristics differing from Windows:", sum(result$differs), "\n")
