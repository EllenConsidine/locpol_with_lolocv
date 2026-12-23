# Conditional benchmark: no production changes and synthetic data only.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "aggregation_synthetic_helpers.R"))
setup <- prepare_aggregation_test(script_dir)
prior <- read.csv(file.path(script_dir, "aggregation_results", "equivalence_v4.csv"))
out_dir <- Sys.getenv("LLKR_STABILITY_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "numerical_stability_results")
if (!dir.exists(out_dir)) stop("Run numerical_stability.R first.")
out_file <- file.path(out_dir, "preliminary_benchmarks_v3.csv")
sample_file <- file.path(out_dir, "preliminary_timing_samples.csv")
if (file.exists(out_file) || file.exists(sample_file)) stop("Refusing to overwrite benchmark results.")

scenarios <- list(
  smooth = make_synthetic_clusters(80L, 8L, signal = "smooth", seed = 102L),
  discrete = make_synthetic_clusters(80L, 8L, exposure = "discrete", seed = 104L),
  nearly_flat = make_synthetic_clusters(80L, 8L, signal = "flat", seed = 107L),
  no_compression = make_synthetic_clusters(80L, 8L, signal = "smooth", seed = 102L)
)
scenarios$no_compression$x <- seq_along(scenarios$no_compression$x) /
  length(scenarios$no_compression$x)

compare <- function(a, b) {
  a <- as.double(a)
  b <- as.double(b)
  if (length(a) != length(b) || !identical(is.na(a), is.na(b)) ||
      !identical(is.nan(a), is.nan(b)) ||
      !identical(is.infinite(a), is.infinite(b))) return(FALSE)
  finite <- is.finite(a) & is.finite(b)
  all(a[is.infinite(a)] == b[is.infinite(b)]) &&
    all(abs(a[finite] - b[finite]) <= 1e-5 + 1e-5 * abs(a[finite]))
}
observe <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}
search <- function(fn) {
  count <- 0L
  fit <- optimise(function(h) {
    count <<- count + 1L
    fn(h)
  }, c(0.0005, 1.5))
  c(bandwidth = fit$minimum, objective = fit$objective, evaluations = count)
}
timed <- function(fn, batch = 1L, repeats = 5L) {
  elapsed <- numeric(repeats)
  value <- NULL
  for (i in seq_len(repeats)) {
    elapsed[i] <- system.time({
      for (j in seq_len(batch)) value <- fn()
    })[["elapsed"]] / batch
  }
  list(seconds = median(elapsed), value = value)
}
out <- list()
samples <- list()
for (name in names(scenarios)) {
  prior_rows <- prior[prior$scenario == name, ]
  if (nrow(prior_rows) == 0L || any(!prior_rows$passed))
    stop("Scenario did not pass all prior equivalence checks: ", name)
  dat <- scenarios[[name]]
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  gd <- grouped_as_data(g)
  warnings_before <- 0L
  for (h in c(0.005, 0.03, 0.15, 1)) {
    ref <- observe(heldout_coefficients(dat, h, setup$dll))
    cand <- observe(heldout_coefficients(gd, h, setup$dll))
    ref_score <- observe(original_objective(dat, h))
    agg_score <- observe(aggregated_cv_objective(h, g, 1L, 0L))
    warnings_before <- warnings_before + length(ref$warnings) + length(cand$warnings) +
      length(ref_score$warnings) + length(agg_score$warnings)
    if (!compare(ref$value, cand$value[g$mapping, , drop = FALSE]) ||
        !compare(ref_score$value, agg_score$value) ||
        (length(ref$warnings) > 0) != (length(cand$warnings) > 0) ||
        (length(ref_score$warnings) > 0) != (length(agg_score$warnings) > 0)) {
      stop("Scenario failed independent pre-benchmark comparison: ", name)
    }
  }
  ref_check <- observe(search(function(h) original_objective(dat, h)))
  agg_check <- observe(search(function(h) aggregated_cv_objective(h, g, 1L, 0L)))
  if (!compare(ref_check$value[1:2], agg_check$value[1:2]))
    stop("Search failed independent pre-benchmark comparison: ", name)
  if (length(ref_check$warnings) || length(agg_check$warnings))
    stop("Scenario's bandwidth search emitted warnings: ", name)

  prep <- timed(function() aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w), 100L)
  ref_eval <- timed(function() original_objective(dat, 0.15), 10L)
  agg_eval <- timed(function() aggregated_cv_objective(0.15, g, 1L, 0L), 100L)
  search_batch <- if (g$G < 100L) 20L else 1L
  ref_fn <- function() search(function(h) original_objective(dat, h))
  agg_fn <- function() {
    current <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
    search(function(h) aggregated_cv_objective(h, current, 1L, 0L))
  }
  ref_samples <- agg_samples <- numeric(5L)
  ref_value <- agg_value <- NULL
  for (r in seq_len(5L)) {
    methods <- if (r %% 2L) c("reference", "aggregated") else c("aggregated", "reference")
    for (method in methods) {
      if (method == "reference") {
        ref_samples[r] <- system.time(ref_value <- ref_fn())[["elapsed"]]
      } else {
        agg_samples[r] <- system.time({
          for (j in seq_len(search_batch)) agg_value <- agg_fn()
        })[["elapsed"]] / search_batch
      }
    }
  }
  samples[[name]] <- data.frame(scenario = name, repetition = seq_len(5L),
                                reference_s = ref_samples,
                                aggregated_s = agg_samples)
  ref_search <- list(seconds = median(ref_samples), value = ref_value)
  agg_search <- list(seconds = median(agg_samples), value = agg_value)
  out[[name]] <- data.frame(
    scenario = name, n = g$n, clusters = length(unique(dat$cluster)), G = g$G,
    n_per_G = g$n / g$G, theoretical_pair_ratio = (g$n / g$G)^2,
    preprocessing_s = prep$seconds, reference_cv_s = ref_eval$seconds,
    aggregated_cv_s = agg_eval$seconds, reference_search_s = ref_search$seconds,
    aggregated_search_including_prep_s = agg_search$seconds,
    measured_search_speedup = ref_search$seconds / agg_search$seconds,
    reference_evaluations = ref_search$value["evaluations"],
    aggregated_evaluations = agg_search$value["evaluations"],
    reference_bandwidth = ref_search$value["bandwidth"],
    aggregated_bandwidth = agg_search$value["bandwidth"],
    bandwidth_abs_diff = abs(ref_search$value["bandwidth"] - agg_search$value["bandwidth"]),
    score_abs_diff = abs(ref_search$value["objective"] - agg_search$value["objective"]),
    grouped_object_bytes = as.numeric(object.size(g)), repetitions = 5L,
    aggregated_search_batch = search_batch,
    preflight_warnings = warnings_before
  )
  cat(sprintf("%s: n=%d G=%d original %.3fs aggregated %.3fs speedup %.2fx\n",
              name, g$n, g$G, ref_search$seconds, agg_search$seconds,
              ref_search$seconds / agg_search$seconds))
  flush.console()
}
write.csv(do.call(rbind, out), out_file, row.names = FALSE)
write.csv(do.call(rbind, samples), sample_file, row.names = FALSE)
cat("Conditional synthetic-only results:", out_file, "\n")
