# Synthetic-only, portable helpers. script_dir is the parent benchmarks directory.
source(file.path(script_dir, "centered_cv_helpers.R"))
source(file.path(script_dir, "aggregation_prototype.R"))

integration_dir <- file.path(script_dir, "integration_validation")

compile_candidate <- function() {
  build <- tempfile("llkr-portable-build-")
  if (!dir.create(build)) stop("Cannot create isolated build directory.")
  files <- c(file.path(script_dir, "centered_cv_prototype.c"),
             file.path(integration_dir, "centered_final_prototype.c"),
             file.path(integration_dir, "platform_info.c"))
  if (!all(file.copy(files, build))) stop("Cannot copy isolated C sources.")
  old <- setwd(build)
  on.exit(setwd(old))
  dll <- paste0("llkr_portable", .Platform$dynlib.ext)
  log <- system2(file.path(R.home("bin"), "R"),
                 c("CMD", "SHLIB", "-o", dll, "centered_final_prototype.c",
                   "platform_info.c"), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status"))) stop(paste(log, collapse = "\n"))
  list(dll = dyn.load(file.path(build, dll)), compile_log = log)
}

result_directory <- function() {
  out <- Sys.getenv("LLKR_INTEGRATION_OUTPUT")
  if (!nzchar(out)) stop("Set LLKR_INTEGRATION_OUTPUT to a fresh output directory.")
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output directory.")
  normalizePath(out, mustWork = TRUE)
}

new_output <- function(out, name) {
  path <- file.path(out, name)
  if (file.exists(path)) stop("Refusing to overwrite: ", path)
  path
}

aggregate_exposure <- function(dat) {
  aggregate_cv_inputs(dat$x, dat$y, rep.int(1L, length(dat$x)), dat$w)
}

final_eval <- function(dat, xeval, h, dll) {
  n <- length(dat$x)
  if (length(dat$y) != n || length(dat$w) != n || !n ||
      any(!is.finite(c(dat$x, dat$y, dat$w, xeval))) || any(dat$w < 0) ||
      length(h) != 1L || !is.finite(h) || h <= 0) stop("Invalid final-fit inputs.")
  result <- .C(getNativeSymbolInfo("centered_final", PACKAGE = dll),
               as.double(dat$x), as.double(dat$y), as.double(dat$w), as.integer(n),
               as.double(h), as.double(xeval), as.integer(length(xeval)),
               intercept = double(length(xeval)), slope = double(length(xeval)),
               det = double(length(xeval)), status = integer(length(xeval)),
               det_status = integer(length(xeval)))
  list(beta = cbind(result$intercept, result$slope), determinant = result$det,
       status = result$status, det_status = result$det_status)
}

grouped_score <- function(dat, g, h, dll) {
  fit <- centered_cv_eval(grouped_as_data(g), h, dll)
  list(score = (g$G * fit$score + g$A) / g$n, status = fit$status, beta = fit$beta)
}

platform_metadata <- function(compiled, out) {
  info <- .C(getNativeSymbolInfo("llkr_platform_info", PACKAGE = compiled$dll),
             info = integer(11))$info
  names(info) <- c("double_bytes", "double_mantissa_bits", "double_min_exp",
                   "double_max_exp", "long_double_bytes", "long_double_mantissa_bits",
                   "long_double_min_exp", "long_double_max_exp", "double_has_subnormal",
                   "long_double_has_subnormal", "radix")
  config <- function(key) {
    ans <- system2(file.path(R.home("bin"), "R"), c("CMD", "config", key),
                   stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(ans, "status"))) stop("Cannot inspect R compiler configuration: ", key)
    paste(ans, collapse = " ")
  }
  cc <- config("CC")
  compiler <- system(paste(cc, "--version"), intern = TRUE, ignore.stderr = FALSE)
  pkgs <- c("locpol.with.lolocv", "Rmpfr", "gmp")
  versions <- vapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE))
    as.character(utils::packageVersion(p)) else "not installed", character(1))
  lines <- c(capture.output(print(Sys.info())), R.version.string,
             paste("compiler:", cc), compiler,
             paste("CFLAGS:", config("CFLAGS")), paste("CPICFLAGS:", config("CPICFLAGS")),
             paste(names(versions), versions, sep = ": "),
             paste(names(info), info, sep = ": "),
             "Range convention: normalized minimum is radix^(MIN_EXP-1);",
             "maximum is (radix-radix^(1-MANT_DIG))*radix^(MAX_EXP-1).",
             "If subnormals are supported, minimum positive is radix^(MIN_EXP-MANT_DIG).",
             "R CMD SHLIB output:", compiled$compile_log,
             capture.output(sessionInfo()))
  writeLines(lines, new_output(out, "platform_metadata.txt"))
  info
}
