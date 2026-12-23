# Batched follow-up timings reduce clock-resolution problems in grouped searches.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
out_file <- file.path(out_dir, "preliminary_benchmark_batched.csv")
if (file.exists(out_file)) stop("Refusing to overwrite previous timings.")
preflight <- read.csv(file.path(out_dir, "preliminary_benchmark.csv"))
if (nrow(preflight) != 16L || any(!preflight$preflight_pass))
  stop("Run the full benchmark preflight successfully before these timings.")
dll <- prepare_centered()
ids <- c("A_original_child", "B_original_group", "C_centered_child", "D_centered_group")
records <- list()
for (clusters in c(40L, 80L, 160L, 320L)) {
  dat <- make_synthetic_clusters(clusters, 8L, signal = "smooth", seed = 102L)
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  gd <- grouped_as_data(g)
  prep_reps <- 100L
  prep_time <- system.time(for (i in seq_len(prep_reps))
    aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w))[["elapsed"]] / prep_reps
  score <- function(id, h) {
    grouped <- substr(id, 1, 1) %in% c("B", "D")
    centered <- substr(id, 1, 1) %in% c("C", "D")
    input <- if (grouped) gd else dat
    val <- if (centered) centered_cv_eval(input, h, dll$centered)$score else
      original_objective(input, h)
    if (grouped) (g$G * val + g$A) / g$n else val
  }
  for (id in ids) {
    grouped <- substr(id, 1, 1) %in% c("B", "D")
    eval_reps <- if (grouped) 50L else if (clusters <= 80L) 10L else 3L
    search_reps <- if (grouped) 10L else 1L
    warnings <- 0L
    eval_time <- system.time(for (i in seq_len(eval_reps)) {
      result <- capture_warnings(score(id, 0.2))
      warnings <- warnings + length(result$warnings)
    })[["elapsed"]] / eval_reps
    evaluations <- 0L
    f <- function(h) {
      evaluations <<- evaluations + 1L
      result <- capture_warnings(score(id, h))
      warnings <<- warnings + length(result$warnings)
      result$value
    }
    search_time <- system.time(for (i in seq_len(search_reps)) {
      result <- capture_warnings(stats::optimise(f, c(0.0005, 1.5)))
      warnings <- warnings + length(result$warnings)
    })[["elapsed"]] / search_reps
    records[[length(records) + 1L]] <- data.frame(
      implementation = id, n = length(dat$x), clusters = clusters, G = g$G,
      preprocessing_seconds = prep_time, prep_repetitions = prep_reps,
      candidate_bandwidth = 0.2, candidate_seconds_mean = eval_time,
      candidate_repetitions = eval_reps, search_seconds_mean = search_time,
      search_including_preprocessing_seconds = search_time + if (grouped) prep_time else 0,
      search_repetitions = search_reps, evaluations_per_search = evaluations / search_reps,
      warnings = warnings)
  }
  cat("Batched timings:", clusters, "clusters\n")
}
write.csv(do.call(rbind, records), out_file, row.names = FALSE)
