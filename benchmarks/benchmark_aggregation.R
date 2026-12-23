# Run after test_aggregation.R, with Rscript --vanilla. Synthetic data only.

arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "aggregation_synthetic_helpers.R"))
if (!requireNamespace("locpol.with.lolocv", quietly = TRUE)) stop("Package required.")
source(file.path(script_dir, "aggregation_prototype.R"))
test_file <- file.path(aggregation_results_dir(script_dir), "equivalence_v4.csv")
if (!file.exists(test_file) || any(!read.csv(test_file)$passed)) {
  stop("Run the equivalence tests successfully before benchmarking.")
}
result_file <- safe_results_directory(script_dir, "benchmarks.csv")
configs <- data.frame(
  label = c("small_continuous", "medium_continuous", "large_continuous",
            "large_discrete", "large_unbalanced", "no_repeats"),
  C = c(100L, 200L, 500L, 500L, 500L, 600L),
  avg = c(8L, 8L, 8L, 8L, 8L, 1L),
  exposure = c("continuous", "continuous", "continuous", "discrete",
               "continuous", "continuous"),
  imbalance = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
)

timed <- function(fn, repeats = 3L) {
  values <- vector("list", repeats)
  seconds <- numeric(repeats)
  for (i in seq_len(repeats)) {
    seconds[i] <- system.time(values[[i]] <- fn())[["elapsed"]]
  }
  list(seconds = median(seconds), value = values[[repeats]])
}
search <- function(fn) {
  count <- 0L
  value <- optimise(function(h) {
    count <<- count + 1L
    fn(h)
  }, c(0.0005, 1.5))
  list(bandwidth = value$minimum, objective = value$objective, evaluations = count)
}
rows <- list()
for (i in seq_len(nrow(configs))) {
  cfg <- configs[i, ]
  dat <- make_synthetic_clusters(cfg$C, cfg$avg, cfg$exposure,
                                 imbalance = cfg$imbalance, seed = 20261222L + i)
  prep <- timed(function() aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w))
  g <- prep$value
  reference <- timed(function() original_objective(dat, 0.15))
  candidate <- timed(function() aggregated_cv_objective(0.15, g, 1L, 0L))
  original <- timed(function() search(function(h) original_objective(dat, h)))
  aggregated <- timed(function() {
    grouped <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
    search(function(h) aggregated_cv_objective(h, grouped, 1L, 0L))
  })
  ref_bw <- original$value$bandwidth
  agg_bw <- aggregated$value$bandwidth
  ref_score <- original$value$objective
  agg_score <- aggregated$value$objective
  all_pass <- abs(reference$value - candidate$value) <=
    1e-5 + 1e-5 * abs(reference$value) &&
    abs(ref_bw - agg_bw) <= 1e-5 + 1e-5 * abs(ref_bw) &&
    abs(ref_score - agg_score) <= 1e-5 + 1e-5 * abs(ref_score)
  rows[[i]] <- data.frame(
    configuration = cfg$label, n = g$n, clusters = cfg$C, G = g$G,
    n_per_G = g$n / g$G, theoretical_pair_ratio = (g$n / g$G)^2,
    preprocessing_s = prep$seconds, reference_cv_s = reference$seconds,
    aggregated_cv_s = candidate$seconds, reference_search_s = original$seconds,
    aggregated_search_including_prep_s = aggregated$seconds,
    measured_search_speedup = original$seconds / aggregated$seconds,
    reference_evaluations = original$value$evaluations,
    aggregated_evaluations = aggregated$value$evaluations,
    reference_bandwidth = ref_bw, aggregated_bandwidth = agg_bw,
    bandwidth_abs_diff = abs(ref_bw - agg_bw),
    cv_score_abs_diff = abs(ref_score - agg_score), agreement = all_pass,
    grouped_object_bytes = as.numeric(object.size(g))
  )
  cat(sprintf("%s n=%d G=%d search %.3fs -> %.3fs %.2fx\n",
              cfg$label, g$n, g$G, original$seconds, aggregated$seconds,
              original$seconds / aggregated$seconds))
  flush.console()
}
out <- do.call(rbind, rows)
write.csv(out, result_file, row.names = FALSE)
cat("Results:", result_file, "\n")
if (any(!out$agreement)) stop("One or more benchmark comparisons failed.")
