# Reproduce the synthetic skewed-exposure discrepancy without changing the estimator.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "aggregation_synthetic_helpers.R"))
setup <- prepare_aggregation_test(script_dir)
trace_file <- safe_results_directory(script_dir, "skewed_search_trace.csv")
detail_file <- safe_results_directory(script_dir, "skewed_diagnostics.csv")

dat <- make_synthetic_clusters(80L, 8L, exposure = "skewed", seed = 105L)
g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
gd <- grouped_as_data(g)
trace <- list()
run_search <- function(method) {
  seqno <- 0L
  optimise(function(h) {
    count <- 0L
    value <- withCallingHandlers(
      if (method == "original") original_objective(dat, h) else
        aggregated_cv_objective(h, g, 1L, 0L),
      warning = function(w) {
        count <<- count + 1L
        invokeRestart("muffleWarning")
      })
    seqno <<- seqno + 1L
    trace[[length(trace) + 1L]] <<- data.frame(
      method = method, evaluation = seqno, bandwidth = h, score = value,
      conditioning_warnings = count)
    value
  }, c(0.0005, 1.5))
}
original <- run_search("original")
aggregated <- run_search("aggregated")
trace_data <- do.call(rbind, trace)
write.csv(trace_data, trace_file, row.names = FALSE, na = "")

diagnose_at <- function(h) {
  warnings_original <- warnings_aggregated <- 0L
  ref <- withCallingHandlers(heldout_coefficients(dat, h, setup$dll),
    warning = function(w) {
      warnings_original <<- warnings_original + 1L
      invokeRestart("muffleWarning")
    })
  candidate <- withCallingHandlers(heldout_coefficients(gd, h, setup$dll),
    warning = function(w) {
      warnings_aggregated <<- warnings_aggregated + 1L
      invokeRestart("muffleWarning")
    })
  expanded <- candidate[g$mapping, , drop = FALSE]
  difference <- abs(ref[, 1] - expanded[, 1])
  if (!any(is.finite(difference))) stop("No finite held-out predictions.")
  index <- which.max(replace(difference, !is.finite(difference), -Inf))
  local_rcond <- function(d) {
    keep <- d$fold != dat$fold[index]
    u <- (d$x[keep] - dat$x[index]) / h
    kernel_weight <- d$w[keep] * dnorm(u)
    s <- matrix(c(sum(kernel_weight), sum(kernel_weight * u),
                  sum(kernel_weight * u), sum(kernel_weight * u * u)), 2, 2)
    rcond(s)
  }
  ref_score <- original_objective(dat, h)
  candidate_score <- aggregated_cv_objective(h, g, 1L, 0L)
  data.frame(
    bandwidth = h, original_score = ref_score, aggregated_score = candidate_score,
    score_abs_diff = abs(ref_score - candidate_score),
    max_intercept_abs_diff = difference[index],
    original_intercept = ref[index, 1], aggregated_intercept = expanded[index, 1],
    original_slope = ref[index, 2], aggregated_slope = expanded[index, 2],
    target_x = dat$x[index], target_fold = dat$fold[index],
    rcond_original_normal_matrix = local_rcond(dat),
    rcond_aggregated_normal_matrix = local_rcond(gd),
    original_conditioning_warnings = warnings_original,
    aggregated_conditioning_warnings = warnings_aggregated)
}
details <- rbind(diagnose_at(original$minimum), diagnose_at(aggregated$minimum))
write.csv(details, detail_file, row.names = FALSE)
cat("Original search:", original$minimum, original$objective, "\n")
cat("Aggregated search:", aggregated$minimum, aggregated$objective, "\n")
print(details, row.names = FALSE)
cat("Trace:", trace_file, "\nDetails:", detail_file, "\n")
