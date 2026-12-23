# Run from any directory: Rscript path/to/fold_benchmark.R
# Requires R's C toolchain. Uses only synthetic data and builds in tempdir().
# The approved comparison uses 1e-5 absolute plus 1e-5 relative tolerance.
# Prototypes are Gaussian-only and do not modify the production implementation.

main <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  script <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(script) != 1L) stop("Run this file with Rscript.")
  script_dir <- dirname(normalizePath(script, mustWork = TRUE))
  source_c <- normalizePath(file.path(script_dir, "..", "src", "locpol.c"),
                            mustWork = TRUE)
  prototype_c <- file.path(script_dir, "fold_benchmark.c")
  build_dir <- tempfile("llkr-fold-benchmark-")
  if (!dir.create(build_dir)) stop("Could not create temporary build directory.")
  if (!all(file.copy(c(source_c, prototype_c), build_dir))) {
    stop("Could not copy benchmark sources to the temporary build directory.")
  }
  old_dir <- setwd(build_dir)
  on.exit(setwd(old_dir), add = TRUE)
  r_cmd <- file.path(R.home("bin"), "R")
  dll <- paste0("fold_benchmark", .Platform$dynlib.ext)
  output <- system2(r_cmd,
                    c("CMD", "SHLIB", "-o", dll,
                      "locpol.c", "fold_benchmark.c"),
                    stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  dyn.load(file.path(build_dir, dll))

  tolerance <- 1e-5
  degree <- 1L
  kernel <- 0L
  methods <- c("reference", "grouped", "pairwise")

  evaluate <- function(method, dat, h, predictions = FALSE) {
    n <- length(dat$x)
    if (method == "reference") {
      score <- .C("regCVBwEvalB", as.double(h), as.double(dat$x),
                  as.double(dat$y), as.double(dat$w), as.integer(n),
                  as.integer(dat$fold), degree, kernel, score = double(1))$score
      if (!predictions) return(list(score = score))
      fit <- .C("looLocPolSmoother", as.double(dat$x), as.double(dat$y),
                as.double(dat$w), as.integer(n), as.double(h), degree, kernel,
                as.integer(0), as.integer(dat$fold), den = double(n),
                beta = double(n * (degree + 1L)))
      return(list(score = score, beta = fit$beta))
    }
    fit <- .C(paste0("cv_", method), as.double(dat$x), as.double(dat$y),
              as.double(dat$w), as.integer(n), as.double(h), degree,
              as.integer(dat$fold), den = double(n),
              beta = double(n * (degree + 1L)), score = double(1))
    list(score = fit$score, beta = fit$beta)
  }

  final_fit <- function(dat, h) {
    n <- length(dat$x)
    xeval <- seq(0, 1, length.out = 100L)
    .C("locPolSmoother", as.double(xeval), as.integer(length(xeval)),
       as.double(dat$x), as.double(dat$y), as.double(dat$w), as.integer(n),
       as.double(h), degree, kernel, as.integer(0),
       den = double(length(xeval)),
       beta = double(length(xeval) * (degree + 1L)))$beta
  }

  compare <- function(reference, candidate, label) {
    if (!identical(unname(is.finite(reference)), unname(is.finite(candidate))) ||
        any(!is.finite(reference))) stop(label, ": non-finite or mismatched results.")
    delta <- abs(reference - candidate)
    max_diff <- max(delta)
    passed <- all(delta <= tolerance + tolerance * abs(reference))
    cat(sprintf("    %-25s max_abs_diff=%.9g  %s\n",
                label, max_diff, if (passed) "PASS" else "FAIL"))
    passed
  }

  select_bw <- function(method, dat) {
    stats::optimise(function(h) evaluate(method, dat, h)$score,
                    interval = c(0.0005, 1.5))$minimum
  }
  time_call <- function(fn, repetitions = 3L) {
    median(replicate(repetitions, system.time(fn())[["elapsed"]]))
  }

  cat("R:", R.version.string, "\n")
  cat("Tolerance: abs(candidate-reference) <= 1e-5 + 1e-5*abs(reference)\n")
  cat("Gaussian kernel, degree 1, optimisation interval c(0.0005, 1.5)\n")
  cat("Timings: median of 3 runs, including fold grouping; compile time excluded.\n")
  cat("CV evaluation timings use batches of 10 and report seconds per evaluation.\n")
  cat("Source built directly from:", source_c, "\n")
  all_passed <- TRUE
  for (n in c(500L, 1000L, 2000L)) {
    set.seed(20261222L + n)
    x <- runif(n)
    y <- sin(2 * pi * x) + rnorm(n, sd = 0.25)
    w <- runif(n, 0.5, 1.5)
    for (case in c("two", "ten", "locations", "uneven")) {
      fold <- switch(case,
        two = sample(rep(seq_len(2L), length.out = n)),
        ten = sample(rep(seq_len(10L), length.out = n)),
        locations = sample(rep(seq_len(n %/% 4L), length.out = n)),
        uneven = sample(c(rep(1L, n %/% 2L),
                          rep(2:10, length.out = n - n %/% 2L))))
      dat <- list(x = x, y = y, w = w, fold = fold)
      cat(sprintf("\nn=%d folds=%s (K=%d)\n", n, case, length(unique(fold))))
      for (h in c(0.05, 0.15, 0.7)) {
        reference <- evaluate("reference", dat, h, predictions = TRUE)
        for (method in methods[-1]) {
          result <- evaluate(method, dat, h, predictions = TRUE)
          all_passed <- compare(reference$score, result$score,
                                paste(method, "CV score at", h)) && all_passed
          all_passed <- compare(reference$beta, result$beta,
                                paste(method, "coefficients at", h)) && all_passed
        }
      }
      eval_times <- vapply(methods, function(m) time_call(function() {
        for (i in seq_len(10L)) evaluate(m, dat, 0.15)
      }) / 10, numeric(1))
      bws <- vapply(methods, function(m) select_bw(m, dat), numeric(1))
      search_times <- vapply(methods, function(m) time_call(function() {
        select_bw(m, dat)
      }), numeric(1))
      cat(sprintf("    bandwidths: reference=%.9g grouped=%.9g pairwise=%.9g\n",
                  bws[1], bws[2], bws[3]))
      ref_fit <- final_fit(dat, bws[1])
      for (method in methods[-1]) {
        all_passed <- compare(bws[1], bws[method],
                              paste(method, "bandwidth")) && all_passed
        all_passed <- compare(ref_fit, final_fit(dat, bws[method]),
                              paste(method, "final coefficients")) && all_passed
      }
      cat(sprintf("    CV evaluation seconds: ref=%.4f grouped=%.4f (%.2fx) pairwise=%.4f (%.2fx)\n",
                  eval_times[1], eval_times[2], eval_times[1] / eval_times[2],
                  eval_times[3], eval_times[1] / eval_times[3]))
      cat(sprintf("    Full search seconds:   ref=%.3f grouped=%.3f (%.2fx) pairwise=%.3f (%.2fx)\n",
                  search_times[1], search_times[2], search_times[1] / search_times[2],
                  search_times[3], search_times[1] / search_times[3]))
    }
  }
  if (!all_passed) stop("At least one comparison exceeded the stated tolerance.")
  cat("\nAll comparisons passed.\n")
}

main()
