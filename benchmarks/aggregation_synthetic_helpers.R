# Shared utilities for the synthetic aggregation tests and benchmarks.

aggregation_script_dir <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) != 1L) stop("Run this script with Rscript.")
  dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
}

prepare_aggregation_test <- function(script_dir) {
  if (!requireNamespace("locpol.with.lolocv", quietly = TRUE)) {
    stop("The locpol.with.lolocv package is required.")
  }
  source(file.path(script_dir, "aggregation_prototype.R"), local = .GlobalEnv)
  src <- normalizePath(file.path(script_dir, "..", "src", "locpol.c"),
                       mustWork = TRUE)
  build <- tempfile("llkr-aggregation-source-")
  if (!dir.create(build) || !file.copy(src, build)) stop("Could not prepare C source.")
  old <- setwd(build)
  on.exit(setwd(old))
  dll <- paste0("aggregation_source", .Platform$dynlib.ext)
  output <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "SHLIB", "-o", dll, "locpol.c"),
                    stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  loaded <- dyn.load(file.path(build, dll))
  list(dll = loaded, source = src)
}

make_synthetic_clusters <- function(C, avg, exposure = "continuous",
                                    signal = "smooth", imbalance = FALSE,
                                    seed = 1L) {
  set.seed(seed)
  counts <- sample.int(2L * avg - 1L, C, replace = TRUE)
  cluster_x <- switch(exposure,
    continuous = runif(C),
    discrete = sample(seq(0, 1, length.out = 9L), C, replace = TRUE),
    skewed = pmin(rexp(C, rate = 5), 1),
    sparse = sample(c(0, 0.5, 1), C, replace = TRUE),
    stop("Unknown synthetic exposure distribution."))
  fold_cluster <- if (imbalance) {
    sample(rep(1:5, length.out = C), C)
  } else {
    sample(rep(1:5, length.out = C))
  }
  if (imbalance) fold_cluster[seq_len(floor(C * 0.45))] <- 1L
  cluster <- rep(seq_len(C), counts)
  x <- cluster_x[cluster]
  fold <- fold_cluster[cluster]
  mean_y <- switch(signal,
    linear = 2 * x,
    smooth = sin(2 * pi * x),
    oscillatory = sin(6 * pi * x),
    flat = rep(0, length(x)),
    stop("Unknown synthetic response."))
  y <- mean_y + rnorm(length(x), sd = if (signal == "flat") 1e-5 else 0.25)
  w <- runif(length(x), 0.25, 2)
  ord <- sample.int(length(x))
  list(x = x[ord], y = y[ord], w = w[ord], fold = fold[ord],
       cluster = cluster[ord], C = C)
}

original_objective <- function(dat, h, deg = 1L) {
  .C("regCVBwEvalB", as.double(h), as.double(dat$x), as.double(dat$y),
     as.double(dat$w), as.integer(length(dat$x)), as.integer(dat$fold),
     as.integer(deg), as.integer(0), res = double(1),
     PACKAGE = "locpol.with.lolocv")$res
}

source_objective <- function(dat, h, dll, deg = 1L) {
  symbol <- getNativeSymbolInfo("regCVBwEvalB", PACKAGE = dll)
  .C(symbol, as.double(h), as.double(dat$x), as.double(dat$y),
     as.double(dat$w), as.integer(length(dat$x)), as.integer(dat$fold),
     as.integer(deg), as.integer(0), res = double(1))$res
}

heldout_coefficients <- function(dat, h, dll, deg = 1L) {
  n <- length(dat$x)
  symbol <- getNativeSymbolInfo("looLocPolSmoother", PACKAGE = dll)
  res <- .C(symbol, as.double(dat$x), as.double(dat$y), as.double(dat$w),
            as.integer(n), as.double(h), as.integer(deg), as.integer(0),
            as.integer(0), as.integer(dat$fold), den = double(n),
            beta = double(n * (deg + 1L)))
  matrix(res$beta, nrow = n, ncol = deg + 1L)
}

grouped_as_data <- function(g) {
  list(x = g$x, y = g$y, w = g$weig, fold = g$loc)
}

aggregation_results_dir <- function(script_dir) {
  dir <- Sys.getenv("LLKR_AGGREGATION_RESULTS_DIR")
  if (!nzchar(dir)) dir <- file.path(script_dir, "aggregation_results")
  dir
}

safe_results_directory <- function(script_dir, name) {
  dir <- aggregation_results_dir(script_dir)
  if (!dir.exists(dir) && !dir.create(dir)) stop("Could not create results directory.")
  file <- file.path(dir, name)
  if (file.exists(file)) stop("Refusing to overwrite previous results: ", file)
  file
}
