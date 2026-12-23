# Preliminary synthetic timings; reject failed aggregation preflight comparisons.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
out_file <- file.path(out_dir, "preliminary_benchmark.csv")
if (!dir.exists(out_dir)) stop("Run the focused checks first.")
if (file.exists(out_file)) stop("Refusing to overwrite previous benchmark.")
dll <- prepare_centered()
ids <- c("A_original_child", "B_original_group", "C_centered_child", "D_centered_group")
records <- list()
for (clusters in c(40L, 80L, 160L, 320L)) {
  dat <- make_synthetic_clusters(clusters, 8L, signal = "smooth", seed = 102L)
  prep <- system.time({
    for (i in seq_len(10L)) g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  })[["elapsed"]] / 10
  gd <- grouped_as_data(g)
  score <- function(id, h) {
    grouped <- substr(id, 1, 1) %in% c("B", "D")
    centered <- substr(id, 1, 1) %in% c("C", "D")
    input <- if (grouped) gd else dat
    val <- if (centered) centered_cv_eval(input, h, dll$centered)$score else
      original_objective(input, h)
    if (grouped) (g$G * val + g$A) / g$n else val
  }
  fixed <- setNames(vapply(ids, function(id) capture_warnings(score(id, 0.2))$value,
                           numeric(1)), ids)
  if (any(!is.finite(fixed)) ||
      !numeric_comparison(fixed[1], fixed[2])$pass ||
      !numeric_comparison(fixed[3], fixed[4])$pass)
    stop("Benchmark candidate preflight failed at ", clusters, " clusters.")
  timings <- setNames(vector("list", length(ids)), ids)
  warnings_fixed <- setNames(integer(length(ids)), ids)
  for (round in seq_len(3L)) {
    order <- if (round %% 2L) ids else rev(ids)
    for (id in order) {
      elapsed <- system.time(result <- capture_warnings(score(id, 0.2)))[["elapsed"]]
      timings[[id]] <- c(timings[[id]], elapsed)
      warnings_fixed[id] <- warnings_fixed[id] + length(result$warnings)
    }
  }
  searches <- setNames(vector("list", length(ids)), ids)
  for (id in ids) {
    evaluations <- 0L
    objective_warnings <- 0L
    f <- function(h) {
      evaluations <<- evaluations + 1L
      res <- capture_warnings(score(id, h))
      objective_warnings <<- objective_warnings + length(res$warnings)
      res$value
    }
    elapsed <- system.time(res <- capture_warnings(stats::optimise(f, c(0.0005, 1.5))))[["elapsed"]]
    searches[[id]] <- list(bandwidth = res$value$minimum, objective = res$value$objective,
                           evaluations = evaluations, elapsed = elapsed,
                           warnings = objective_warnings + length(res$warnings))
  }
  bw <- vapply(searches, `[[`, numeric(1), "bandwidth")
  for (h in unique(c(0.2, bw))) {
    a <- capture_warnings(heldout_coefficients(dat, h, dll$original))$value
    b <- capture_warnings(heldout_coefficients(gd, h, dll$original))$value[g$mapping, , drop = FALSE]
    cfit <- centered_cv_eval(dat, h, dll$centered)
    dfit <- centered_cv_eval(gd, h, dll$centered)
    if (!numeric_comparison(a, b)$pass ||
        !numeric_comparison(cfit$beta, dfit$beta[g$mapping, , drop = FALSE])$pass ||
        !numeric_comparison(score("A_original_child", h), score("B_original_group", h))$pass ||
        !numeric_comparison(score("C_centered_child", h), score("D_centered_group", h))$pass)
      stop("Benchmark held-out or objective preflight failed at ", clusters,
           " clusters, bandwidth ", sprintf("%.17g", h))
  }
  if (!numeric_comparison(bw[1], bw[2])$pass || !numeric_comparison(bw[3], bw[4])$pass)
    stop("Benchmark selected-bandwidth preflight failed at ", clusters, " clusters.")
  for (id in ids) {
    n_input <- if (substr(id, 1, 1) %in% c("B", "D")) g$G else length(dat$x)
    s <- searches[[id]]
    records[[length(records) + 1L]] <- data.frame(
      implementation = id, n = length(dat$x), clusters = clusters, G = g$G,
      preprocessing_seconds = prep, candidate_bandwidth = 0.2,
      candidate_seconds_mean = mean(timings[[id]]),
      candidate_seconds_min = min(timings[[id]]), candidate_repetitions = length(timings[[id]]),
      candidate_warnings = warnings_fixed[id], search_seconds = s$elapsed,
      search_including_preprocessing_seconds = s$elapsed +
        if (substr(id, 1, 1) %in% c("B", "D")) prep else 0,
      evaluations = s$evaluations, search_warnings = s$warnings,
      selected_bandwidth = sprintf("%.17g", s$bandwidth), selected_objective = s$objective,
      data_object_bytes = as.numeric(object.size(dat)),
      group_object_bytes = as.numeric(object.size(g)),
      centered_scratch_bytes = if (substr(id, 1, 1) %in% c("C", "D")) 8 * n_input else NA_real_,
      preflight_pass = TRUE)
  }
  cat("Benchmarked", clusters, "clusters;", length(dat$x), "observations;", g$G, "groups\n")
}
out <- do.call(rbind, records)
write.csv(out, out_file, row.names = FALSE)
cat("Timings are preliminary and conditional on the tested agreement checks.\n")
