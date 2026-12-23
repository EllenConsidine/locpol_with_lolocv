# Cross-platform synthetic CV and saved-MPFR validation; no Rmpfr needed.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
script_dir <- dirname(dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE)))
source(file.path(script_dir, "integration_validation", "common.R"))
out <- result_directory()
result_file <- new_output(out, "cross_platform_validation.csv")
trace_file <- new_output(out, "optimizer_trace_current.csv")
diagnostic_file <- new_output(out, "optimizer_diagnostics.csv")
fixture <- readRDS(file.path(integration_dir, "synthetic_reference_fixture.rds"))
compiled <- compile_candidate()
platform_metadata(compiled, out)
dll <- compiled$dll
rows <- trace_rows <- optimizer_rows <- list()
compare <- function(scenario, metric, bandwidth, reference, candidate, a, b) {
  z <- numeric_comparison(a, b)
  rows[[length(rows) + 1L]] <<- data.frame(
    scenario = scenario, metric = metric, bandwidth = sprintf("%.17g", bandwidth),
    reference = reference, candidate = candidate, pass = z$pass,
    max_abs = z$max_abs, max_rel = z$max_rel,
    missing_reference = z$missing_ref, missing_candidate = z$missing_candidate)
}
for (name in names(fixture$scenarios)) {
  cat("Portable validation:", name, "\n")
  dat <- fixture$scenarios[[name]]
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  gd <- grouped_as_data(g)
  first <- match(seq_len(g$G), g$mapping)
  old <- fixture$coefficients[fixture$coefficients$scenario == name, ]
  for (h_text in unique(old$bandwidth)) {
    h <- as.numeric(h_text)
    child <- centered_cv_eval(dat, h, dll)
    group <- centered_cv_eval(gd, h, dll)
    compare(name, "heldout_intercept", h, "child", "group",
            child$beta[first, 1], group$beta[, 1])
    compare(name, "heldout_slope", h, "child", "group",
            child$beta[first, 2], group$beta[, 2])
    compare(name, "heldout_status", h, "child", "group",
            child$status[first], group$status)
    compare(name, "corrected_objective", h, "child", "group", child$score,
            (g$G * group$score + g$A) / g$n)
    for (id in c("C_centered_child", "D_centered_group")) {
      expected <- old[old$bandwidth == h_text & old$implementation == id, ]
      if (nrow(expected) != g$G || any(expected$group != seq_len(g$G)) ||
          any(as.numeric(expected$exposure) != g$x) || any(expected$fold != g$loc))
        stop("Fixture group keys or ordering differ in ", name, ".")
      current <- if (id == "C_centered_child") child$beta[first, , drop = FALSE] else group$beta
      status <- if (id == "C_centered_child") child$status[first] else group$status
      compare(name, "heldout_intercept_prior", h, id, "current",
              as.numeric(expected$intercept), current[, 1])
      compare(name, "heldout_slope_prior", h, id, "current",
              as.numeric(expected$slope), current[, 2])
      compare(name, "heldout_status_prior", h, id, "current", expected$status, status)
    }
  }
  searches <- list()
  for (id in c("C_centered_child", "D_centered_group")) {
    evaluate <- function(h) if (id == "C_centered_child") centered_cv_eval(dat, h, dll) else
      grouped_score(dat, g, h, dll)
    score <- function(h) evaluate(h)$score
    trace <- fixture$trace[fixture$trace$scenario == name & fixture$trace$implementation == id, ]
    for (i in seq_len(nrow(trace))) {
      h <- as.numeric(trace$bandwidth[i])
      compare(name, "trace_objective_prior", h, id, "current",
              as.numeric(trace$objective[i]), score(h))
    }
    trace_current <- list()
    objective <- function(h) {
      fit <- evaluate(h)
      status <- tabulate(fit$status + 1L, nbins = 5L)
      trace_current[[length(trace_current) + 1L]] <<- data.frame(
        scenario = name, implementation = id, iteration = length(trace_current) + 1L,
        bandwidth = sprintf("%.17g", h), objective = sprintf("%.17g", fit$score),
        status_1 = status[2], status_2 = status[3], status_3 = status[4], status_4 = status[5])
      fit$score
    }
    opt <- capture_warnings(stats::optimise(objective, c(0.0005, 1.5)))
    trace_rows <- c(trace_rows, trace_current)
    searches[[id]] <- opt$value
    previous <- fixture$prior_searches[[name]]$searches[[id]]$result
    optimizer_rows[[length(optimizer_rows) + 1L]] <- data.frame(
      scenario = name, implementation = id, evaluations = length(trace_current),
      nonfinite_objectives = sum(vapply(trace_current, function(x)
        x$objective %in% c("NA", "NaN", "Inf", "-Inf"), logical(1))),
      warnings = length(opt$warnings),
      prior_warnings = length(fixture$prior_searches[[name]]$searches[[id]]$warnings))
    compare(name, "selected_bandwidth_prior", NA_real_, id, "current",
            previous$minimum, opt$value$minimum)
    compare(name, "selected_objective_prior", NA_real_, id, "current",
            previous$objective, opt$value$objective)
    for (kind in c("selected", "centered_child_fixed")) {
      expected <- fixture$curves[fixture$curves$scenario == name &
                                   fixture$curves$implementation == id &
                                   fixture$curves$bandwidth_type == kind, ]
      h <- as.numeric(expected$bandwidth[1])
      input <- if (id == "C_centered_child") dat else gd
      fit <- centered_grid_eval(input, as.numeric(expected$x), h, dll)
      compare(name, paste0("curve_intercept_prior_", kind), h, id, "current",
              as.numeric(expected$intercept), fit$beta[, 1])
      compare(name, paste0("curve_slope_prior_", kind), h, id, "current",
              as.numeric(expected$slope), fit$beta[, 2])
    }
  }
  compare(name, "selected_bandwidth", NA_real_, "child", "group",
          searches$C_centered_child$minimum, searches$D_centered_group$minimum)
  compare(name, "selected_objective", NA_real_, "child", "group",
          searches$C_centered_child$objective, searches$D_centered_group$objective)
  xe <- seq(min(dat$x), max(dat$x), length.out = 100L)
  selected_child <- centered_grid_eval(dat, xe, searches$C_centered_child$minimum, dll)
  selected_group <- centered_grid_eval(gd, xe, searches$D_centered_group$minimum, dll)
  compare(name, "selected_curve_intercept", NA_real_, "child", "group",
          selected_child$beta[, 1], selected_group$beta[, 1])
  compare(name, "selected_curve_slope", NA_real_, "child", "group",
          selected_child$beta[, 2], selected_group$beta[, 2])
  compare(name, "selected_curve_status", NA_real_, "child", "group",
          selected_child$status, selected_group$status)
  for (id in c("C_centered_child", "D_centered_group")) {
    expected <- fixture$curves[fixture$curves$scenario == name &
                                 fixture$curves$implementation == id &
                                 fixture$curves$bandwidth_type == "selected", ]
    current <- if (id == "C_centered_child") selected_child else selected_group
    compare(name, "selected_curve_intercept_prior", NA_real_, id, "current",
            as.numeric(expected$intercept), current$beta[, 1])
    compare(name, "selected_curve_slope_prior", NA_real_, id, "current",
            as.numeric(expected$slope), current$beta[, 2])
  }
  for (h in unique(c(searches$C_centered_child$minimum, searches$D_centered_group$minimum))) {
    a <- centered_grid_eval(dat, xe, h, dll)
    b <- centered_grid_eval(gd, xe, h, dll)
    compare(name, "final_intercept", h, "child", "group", a$beta[, 1], b$beta[, 1])
    compare(name, "final_slope", h, "child", "group", a$beta[, 2], b$beta[, 2])
    compare(name, "final_status", h, "child", "group", a$status, b$status)
  }
}
for (i in seq_len(nrow(fixture$mpfr_2048))) {
  p <- fixture$mpfr_2048[i, ]
  dat <- fixture$scenarios[[p$scenario]]
  h <- as.numeric(p$bandwidth)
  x <- as.numeric(p$x)
  index <- which(dat$x == x & dat$fold == p$fold)[1]
  if (is.na(index)) stop("Saved MPFR target not present in the exact synthetic fixture.")
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  a <- centered_cv_eval(dat, h, dll)
  b <- centered_cv_eval(grouped_as_data(g), h, dll)
  ref <- c(p$mpfr_2048_intercept, p$mpfr_2048_slope)
  compare(p$scenario, "mpfr_2048", h, "saved_mpfr", "child", ref, a$beta[index, ])
  compare(p$scenario, "mpfr_2048", h, "saved_mpfr", "group", ref,
          b$beta[g$mapping[index], ])
}
results <- do.call(rbind, rows)
write.csv(results, result_file, row.names = FALSE)
write.csv(do.call(rbind, trace_rows), trace_file, row.names = FALSE)
write.csv(do.call(rbind, optimizer_rows), diagnostic_file, row.names = FALSE)
cat("Portable checks:", nrow(results), "failed:", sum(!results$pass), "\n")
if (any(!results$pass)) stop("Portable validation differences recorded in ", result_file)
