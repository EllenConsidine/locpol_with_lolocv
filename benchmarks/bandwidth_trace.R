# Run with Rscript --vanilla path/to/bandwidth_trace.R.
# Investigation approved on 2026-12-22: trace the existing search on synthetic
# data only. Do not change the production interval, tolerance, or CV objective.

main <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  script <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(script) != 1L) stop("Run this file with Rscript.")
  script_dir <- dirname(normalizePath(script, mustWork = TRUE))
  package_dir <- dirname(script_dir)
  result_dir <- file.path(script_dir, "bandwidth_trace_results")
  if (dir.exists(result_dir)) {
    stop("Results directory already exists; preserve or relocate it before rerunning.")
  }
  build_dir <- tempfile("llkr-bandwidth-trace-")
  if (!dir.create(build_dir)) stop("Could not create temporary build directory.")
  source_c <- file.path(package_dir, "src", "locpol.c")
  if (!file.copy(source_c, build_dir)) stop("Could not copy the C source.")
  old_dir <- setwd(build_dir)
  on.exit(setwd(old_dir), add = TRUE)
  dll <- paste0("bandwidth_trace", .Platform$dynlib.ext)
  output <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "SHLIB", "-o", dll, "locpol.c"),
                    stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  dll_path <- file.path(build_dir, dll)
  dyn.load(dll_path)
  on.exit(dyn.unload(dll_path), add = TRUE)
  source_env <- new.env()
  sys.source(file.path(package_dir, "R", "locpol.R"), envir = source_env)
  interval <- source_env$.lokestOptInt
  # Treat conditioning warnings as failures, rather than timings of invalid fits.
  old_options <- options(warn = 2)
  on.exit(options(old_options), add = TRUE)

  traces <- summaries <- list()
  for (n in c(500L, 2000L)) {
    set.seed(20261222L + n)
    x <- runif(n)
    noise <- rnorm(n, sd = 0.25)
    weights <- runif(n, 0.5, 1.5)
    location <- rep(seq_len(n %/% 4L), each = 4L)
    location_folds <- sample(rep(seq_len(5L), length.out = max(location)))
    folds <- location_folds[location]
    signals <- list(
      smooth = sin(2 * pi * x),
      oscillatory = sin(6 * pi * x),
      linear = 2 * x
    )
    for (shape in names(signals)) {
      y <- signals[[shape]] + noise
      scenario <- paste(shape, n, sep = "_")
      rows <- list()
      objective <- function(h) {
        start <- proc.time()[["elapsed"]]
        score <- .C("regCVBwEvalB", as.double(h), as.double(x),
                    as.double(y), as.double(weights), as.integer(n),
                    as.integer(folds), as.integer(1), as.integer(0),
                    score = double(1))$score
        seconds <- proc.time()[["elapsed"]] - start
        if (!is.finite(score)) stop("Non-finite CV score in ", scenario)
        rows[[length(rows) + 1L]] <<- data.frame(
          scenario = scenario, n = n, shape = shape,
          evaluation = length(rows) + 1L, bandwidth = h, score = score,
          elapsed_seconds = seconds
        )
        score
      }
      start <- proc.time()[["elapsed"]]
      fit <- optimise(objective, interval = interval)
      seconds <- proc.time()[["elapsed"]] - start
      trace <- do.call(rbind, rows)
      # This hindsight window is descriptive, not a proposed search interval.
      trace$within_factor_two <- trace$bandwidth >= fit$minimum / 2 &
        trace$bandwidth <= fit$minimum * 2
      first_near <- which(trace$within_factor_two)[1L]
      if (is.na(first_near)) stop("Search never visited its selected region.")
      if (abs(fit$objective - min(trace$score)) > 1e-12) {
        stop("Returned objective does not match the best traced score.")
      }
      traces[[scenario]] <- trace
      summaries[[scenario]] <- data.frame(
        scenario = scenario, n = n, shape = shape, folds = 5L,
        selected_bandwidth = fit$minimum, cv_score = fit$objective,
        evaluations = nrow(trace),
        first_evaluation_within_factor_two = first_near,
        preceding_evaluations = first_near - 1L,
        evaluations_outside_factor_two = sum(!trace$within_factor_two),
        search_elapsed_seconds = seconds,
        cv_elapsed_seconds = sum(trace$elapsed_seconds)
      )
      cat(sprintf("%s: h=%.9g calls=%d first_near=%d elapsed=%.3fs\n",
                  scenario, fit$minimum, nrow(trace), first_near, seconds))
      flush.console()
    }
  }
  trace <- do.call(rbind, traces)
  summary <- do.call(rbind, summaries)
  if (!dir.create(result_dir)) stop("Could not create results directory.")
  write.csv(trace, file.path(result_dir, "evaluations.csv"), row.names = FALSE)
  write.csv(summary, file.path(result_dir, "summary.csv"), row.names = FALSE)
  report <- c(
    "LLKR bandwidth search trace: synthetic data only",
    paste("R:", R.version.string),
    paste("Source MD5:", unname(tools::md5sum(source_c))),
    paste("Search interval:", paste(interval, collapse = ", ")),
    paste("optimise default tolerance:", .Machine$double.eps^0.25),
    "Gaussian kernel; degree 1; positive unequal weights; five location-grouped folds.",
    "Each synthetic location has four observations; no confidential data accessed.",
    "Seed = 20261222 + n; one dataset per size; same noise and folds across shapes.",
    "The current C source is compiled in an R temporary directory.",
    "No production code, statistical defaults, or bandwidth selection policy changed.",
    "",
    "Each row of evaluations.csv is an actual CV call made by optimise().",
    "The factor-two region is defined retrospectively around the selected bandwidth.",
    "Counts outside it are descriptive, NOT measured avoidable calls or speedups.",
    "A usable pilot would need to find an adequate interval without knowing the answer.",
    "No pilot rule, narrower interval, or alternative optimizer was tested.",
    "Linear signals are included to expose cases favoring the upper interval boundary.",
    "Scores along a single search path do not establish global optimality.",
    "Single-run timings on a shared machine are indicative, not a speed benchmark.",
    "",
    capture.output(print(summary, row.names = FALSE, digits = 9))
  )
  writeLines(report, file.path(result_dir, "report.txt"))
  plot_file <- file.path(result_dir, "search_paths.svg")
  svg(plot_file, width = 12, height = 8)
  tryCatch({
    par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
    for (scenario in names(traces)) {
      path <- traces[[scenario]]
      selected <- summary$selected_bandwidth[summary$scenario == scenario]
      plot(path$evaluation, path$bandwidth, type = "b", log = "y",
           xlab = "CV evaluation", ylab = "Candidate bandwidth",
           main = scenario, ylim = interval)
      abline(h = selected, col = "blue", lty = 2)
    }
  }, finally = dev.off())
  cat("\nResults:", result_dir, "\n")
}

main()
