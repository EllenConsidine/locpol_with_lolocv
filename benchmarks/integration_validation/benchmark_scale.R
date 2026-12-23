# Staged synthetic benchmarks. No production data or unaggregated large-N CV.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
out <- result_directory()
summary_file <- new_output(out, "scale_benchmark.csv")
trace_file <- new_output(out, "scale_search_trace.csv")
validation_file <- file.path(out, "cross_platform_validation.csv")
if (!file.exists(validation_file)) stop("Run portable validation successfully before benchmarking.")
validation <- read.csv(validation_file)
if (!nrow(validation) || anyNA(validation$pass) || any(!validation$pass))
  stop("Portable validation did not pass; benchmark is gated.")
budget <- as.numeric(Sys.getenv("LLKR_BENCH_BUDGET_SECONDS", "480"))
if (length(budget) != 1L || !is.finite(budget) || budget <= 0) stop("Invalid benchmark budget.")
sizes <- c(1000L, 5000L, 10000L, 20000L, 37500L)
if (nzchar(Sys.getenv("LLKR_BENCH_GROUPS"))) {
  sizes <- as.integer(strsplit(Sys.getenv("LLKR_BENCH_GROUPS"), ",", fixed = TRUE)[[1]])
  if (anyNA(sizes) || any(sizes < 10L) || is.unsorted(sizes, strictly = TRUE))
    stop("LLKR_BENCH_GROUPS must be increasing integers >= 10.")
  if (sizes[1] > 1000L) sizes <- c(1000L, sizes)
}
compiled <- compile_candidate()
dll <- compiled$dll
started <- proc.time()[["elapsed"]]
remaining <- function() budget - (proc.time()[["elapsed"]] - started)
make_data <- function(groups, kind) {
  set.seed(491L + groups)
  # In the tied design two distinct clusters share each exposure-fold group.
  copies <- if (kind == "continuous") 1L else 2L
  group <- rep(seq_len(groups), each = 8L * copies)
  cluster <- rep(seq_len(groups * copies), each = 8L)
  fold <- (group - 1L) %% 5L + 1L
  x <- if (kind == "continuous") group / (groups + 1) else
    ((group - 1L) %/% 5L) / (ceiling(groups / 5) + 1)
  y <- sin(2 * pi * x) + rnorm(length(x), sd = 0.25)
  w <- runif(length(x), 0.25, 2)
  list(x = x, y = y, w = w, fold = fold, cluster = cluster)
}
results <- traces <- list()
flush_progress <- function() {
  write.csv(do.call(rbind, results), summary_file, row.names = FALSE)
  if (length(traces)) write.csv(do.call(rbind, traces), trace_file, row.names = FALSE) else
    write.csv(data.frame(), trace_file, row.names = FALSE)
}
last_g <- NA_real_
last_eval <- NA_real_
for (groups in sizes) for (kind in c("continuous", "discrete_ties")) {
  # The most recent measured candidate establishes an intentionally conservative
  # quadratic estimate; estimates are never labeled as measurements.
  predicted <- if (is.finite(last_eval)) last_eval * (groups / last_g)^2 else NA_real_
  if (remaining() <= 0 || (is.finite(predicted) && 2 * predicted > remaining())) {
    results[[length(results) + 1L]] <- data.frame(
      design = kind, requested_G = groups, n = NA_integer_, clusters = NA_integer_,
      G = NA_integer_, aggregation_seconds = NA_real_, candidate_repetitions = 0L,
      candidate_seconds_mean = NA_real_, candidate_objective = NA_real_,
      candidate_objective_nonfinite = NA, projected_candidate_seconds = predicted,
      projected_search_seconds = NA_real_, search_seconds = NA_real_,
      evaluations = 0L, missing_objectives = NA_integer_,
      search_warnings = NA_integer_, selected_bandwidth = NA_real_,
      missing_groups_1 = NA_integer_, missing_groups_2 = NA_integer_,
      missing_groups_3 = NA_integer_, missing_groups_4 = NA_integer_,
      missing_children_1 = NA_integer_, missing_children_2 = NA_integer_,
      missing_children_3 = NA_integer_, missing_children_4 = NA_integer_,
      r_heap_high_water_mb = NA_real_, search_status = "skipped_budget_before_candidate")
    flush_progress()
    next
  }
  gc(reset = TRUE)
  dat <- make_data(groups, kind)
  prep <- system.time(g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w))[["elapsed"]]
  if (g$G != groups || length(unique(dat$cluster)) * 8L != length(dat$x))
    stop("Synthetic design did not achieve its stated group or cluster counts.")
  gd <- grouped_as_data(g)
  evals <- numeric()
  candidate <- NULL
  for (i in seq_len(2L)) {
    if (i > 1L && remaining() < 2 * evals[1]) break
    elapsed <- system.time(candidate <- centered_cv_eval(gd, 0.2, dll))[["elapsed"]]
    evals <- c(evals, elapsed)
  }
  last_g <- groups
  last_eval <- max(mean(evals), 0.001)
  projected_search <- last_eval * 20 * 1.5
  search <- NULL
  count <- missing <- warning_count <- 0L
  if (remaining() > projected_search) {
    objective <- function(h) {
      if (remaining() < 2 * last_eval) {
        stop(structure(list(message = "Benchmark budget reached between objective evaluations.",
                            call = NULL), class = c("llkr_budget_stop", "error", "condition")))
      }
      count <<- count + 1L
      fit <- centered_cv_eval(gd, h, dll)
      value <- (g$G * fit$score + g$A) / g$n
      if (!is.finite(value)) missing <<- missing + 1L
      counts <- tabulate(fit$status + 1L, nbins = 5L)
      child_counts <- tabulate(fit$status[g$mapping] + 1L, nbins = 5L)
      traces[[length(traces) + 1L]] <<- data.frame(
        design = kind, G = groups, evaluation = count, bandwidth = sprintf("%.17g", h),
        objective = sprintf("%.17g", value), status_1_groups = counts[2],
        status_2_groups = counts[3], status_3_groups = counts[4], status_4_groups = counts[5],
        status_1_children = child_counts[2], status_2_children = child_counts[3],
        status_3_children = child_counts[4], status_4_children = child_counts[5])
      value
    }
    search_elapsed <- system.time(search <- tryCatch(
      capture_warnings(stats::optimise(objective, c(0.0005, 1.5))),
      llkr_budget_stop = function(e) e))[["elapsed"]]
    if (inherits(search, "llkr_budget_stop")) {
      warning_count <- NA_integer_
      search_status <- "interrupted_budget_between_evaluations"
      cat(conditionMessage(search), "\n")
    } else {
      warning_count <- length(search$warnings)
      search_status <- "measured"
    }
  } else {
    search_elapsed <- NA_real_
    search_status <- "skipped_projected_search_exceeds_budget"
  }
  status_counts <- tabulate(candidate$status + 1L, nbins = 5L)
  child_counts <- tabulate(candidate$status[g$mapping] + 1L, nbins = 5L)
  candidate_objective <- (g$G * candidate$score + g$A) / g$n
  heap <- sum(gc()[, 6])
  results[[length(results) + 1L]] <- data.frame(
    design = kind, requested_G = groups, n = length(dat$x), clusters = length(unique(dat$cluster)),
    G = g$G, aggregation_seconds = prep, candidate_repetitions = length(evals),
    candidate_seconds_mean = mean(evals), candidate_objective = candidate_objective,
    candidate_objective_nonfinite = !is.finite(candidate_objective),
    projected_candidate_seconds = predicted, projected_search_seconds = projected_search,
    search_seconds = search_elapsed, evaluations = count,
    missing_objectives = if (is.null(search)) NA_integer_ else missing,
    search_warnings = if (is.null(search)) NA_integer_ else warning_count,
    selected_bandwidth = if (is.null(search) || inherits(search, "llkr_budget_stop"))
      NA_real_ else search$value$minimum,
    missing_groups_1 = status_counts[2], missing_groups_2 = status_counts[3],
    missing_groups_3 = status_counts[4], missing_groups_4 = status_counts[5],
    missing_children_1 = child_counts[2], missing_children_2 = child_counts[3],
    missing_children_3 = child_counts[4], missing_children_4 = child_counts[5],
    r_heap_high_water_mb = heap, search_status = search_status)
  flush_progress()
  cat("Benchmarked", kind, "G =", groups, "candidate =", mean(evals),
      "search =", search_status, "remaining =", remaining(), "\n")
}
cat("Total benchmark elapsed seconds:", proc.time()[["elapsed"]] - started,
    "budget:", budget, "\n")
