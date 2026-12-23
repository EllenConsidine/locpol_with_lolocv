# Complete four-way synthetic CV comparison. Output files are never overwritten.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(script_dir, "centered_cv_helpers.R"))
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
if (!dir.exists(out_dir) && !dir.create(out_dir)) stop("Cannot create output directory.")
outputs <- c("full_cv_results.rds", "cv_summary.csv", "search_trace.csv",
             "heldout_group_coefficients.csv", "curves.csv", "skew_objectives.csv",
             "skew_objectives.svg", "skew_curves.svg")
if (any(file.exists(file.path(out_dir, outputs)))) stop("Refusing to overwrite previous results.")
dll <- prepare_centered()
scenarios <- centered_scenarios()
implementations <- c("A_original_child", "B_original_group",
                     "C_centered_child", "D_centered_group")
is_group <- function(id) substr(id, 1, 1) %in% c("B", "D")
is_centered <- function(id) substr(id, 1, 1) %in% c("C", "D")
score <- function(dat, g, gd, id, h) {
  input <- if (is_group(id)) gd else dat
  val <- if (is_centered(id)) centered_cv_eval(input, h, dll$centered)$score else
    original_objective(input, h)
  if (is_group(id)) (g$G * val + g$A) / g$n else val
}
heldout <- function(dat, g, gd, id, h) {
  input <- if (is_group(id)) gd else dat
  ans <- if (is_centered(id)) centered_cv_eval(input, h, dll$centered) else {
    beta <- heldout_coefficients(input, h, dll$original)
    list(beta = beta, status = ifelse(is.finite(beta[, 1]) & is.finite(beta[, 2]), 0L, -1L))
  }
  if (!is_group(id)) {
    first <- match(seq_len(g$G), g$mapping)
    ans$beta <- ans$beta[first, , drop = FALSE]
    ans$status <- ans$status[first]
  }
  ans
}
curve <- function(dat, gd, id, h, x) {
  input <- if (is_group(id)) gd else dat
  if (is_centered(id)) return(centered_grid_eval(input, x, h, dll$centered)$beta)
  fit <- locpol.with.lolocv::locPolSmootherC(
    input$x, input$y, x, h, 1L, locpol.with.lolocv::gaussK, weig = input$w)
  as.matrix(fit[, c("beta0", "beta1")])
}
fmt <- function(x) sprintf("%.17g", x)
unfmt <- function(x) as.double(replace(x, x == "NA", NA_character_))
summary_rows <- trace_rows <- coefficient_rows <- curve_rows <- problem_rows <- list()
all_results <- list()
add_comparison <- function(scenario, metric, h, ref_name, candidate_name, a, b) {
  z <- numeric_comparison(a, b)
  summary_rows[[length(summary_rows) + 1L]] <<- data.frame(
    scenario = scenario, metric = metric, bandwidth = fmt(h),
    reference = ref_name, candidate = candidate_name, pass = z$pass,
    missing_reference = z$missing_ref, missing_candidate = z$missing_candidate,
    max_abs = z$max_abs, max_rel = z$max_rel)
}
pairs <- list(c("A_original_child", "B_original_group"),
              c("C_centered_child", "D_centered_group"),
              c("A_original_child", "C_centered_child"),
              c("B_original_group", "D_centered_group"))
for (name in names(scenarios)) {
  cat("Full CV scenario:", name, "\n")
  dat <- scenarios[[name]]
  g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
  gd <- grouped_as_data(g)
  searches <- setNames(vector("list", length(implementations)), implementations)
  for (id in implementations) {
    trace <- list()
    objective <- function(h) {
      result <- capture_warnings(score(dat, g, gd, id, h))
      trace[[length(trace) + 1L]] <<- data.frame(
        scenario = name, implementation = id, iteration = length(trace) + 1L,
        bandwidth = fmt(h), objective = fmt(result$value),
        warning_count = length(result$warnings),
        first_warning = if (length(result$warnings)) result$warnings[1] else "")
      result$value
    }
    search <- capture_warnings(stats::optimise(objective, c(0.0005, 1.5)))
    searches[[id]] <- list(result = search$value, warnings = search$warnings)
    trace_rows <- c(trace_rows, trace)
  }
  selected <- vapply(searches, function(x) x$result$minimum, numeric(1))
  for (pair in pairs)
    add_comparison(name, "selected_bandwidth", NA_real_, pair[1], pair[2],
                   selected[pair[1]], selected[pair[2]])
  candidates <- unique(c(0.005, 0.02, 0.08, 0.2, 0.6, 1.2, unname(selected)))
  for (h in candidates) {
    fits <- setNames(vector("list", length(implementations)), implementations)
    objectives <- setNames(numeric(length(implementations)), implementations)
    for (id in implementations) {
      fits[[id]] <- capture_warnings(heldout(dat, g, gd, id, h))
      objectives[id] <- capture_warnings(score(dat, g, gd, id, h))$value
      f <- fits[[id]]$value
      coefficient_rows[[length(coefficient_rows) + 1L]] <- data.frame(
        scenario = name, bandwidth = fmt(h), implementation = id,
        group = seq_len(g$G), exposure = fmt(g$x), fold = g$loc,
        intercept = fmt(f$beta[, 1]), slope = fmt(f$beta[, 2]), status = f$status,
        warnings = length(fits[[id]]$warnings))
    }
    for (pair in pairs) {
      a <- fits[[pair[1]]]$value$beta
      b <- fits[[pair[2]]]$value$beta
      add_comparison(name, "heldout_intercept", h, pair[1], pair[2], a[, 1], b[, 1])
      add_comparison(name, "heldout_slope", h, pair[1], pair[2], a[, 2], b[, 2])
      add_comparison(name, "cv_objective", h, pair[1], pair[2],
                     objectives[pair[1]], objectives[pair[2]])
    }
    bad <- rep(FALSE, g$G)
    for (pair in pairs) for (j in 1:2) {
      a <- fits[[pair[1]]]$value$beta[, j]
      b <- fits[[pair[2]]]$value$beta[, j]
      bad <- bad | xor(is.finite(a), is.finite(b)) |
        (is.finite(a) & is.finite(b) & abs(a - b) > 1e-5 + 1e-5 * abs(a))
    }
    if (any(bad)) {
      inds <- which(bad)
      entry <- data.frame(scenario = name, bandwidth = h, group = inds,
                          x = g$x[inds], fold = g$loc[inds])
      for (id in implementations) {
        entry[[paste0(substr(id, 1, 1), "_intercept")]] <- fits[[id]]$value$beta[inds, 1]
        entry[[paste0(substr(id, 1, 1), "_slope")]] <- fits[[id]]$value$beta[inds, 2]
      }
      problem_rows[[length(problem_rows) + 1L]] <- entry
    }
  }
  grid <- seq(min(dat$x), max(dat$x), length.out = 100L)
  for (id in implementations) {
    for (kind in c("selected", "centered_child_fixed")) {
      h <- if (kind == "selected") selected[id] else selected["C_centered_child"]
      result <- capture_warnings(curve(dat, gd, id, h, grid))
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(
        scenario = name, implementation = id, bandwidth_type = kind, bandwidth = fmt(h),
        x = fmt(grid), intercept = fmt(result$value[, 1]), slope = fmt(result$value[, 2]),
        warnings = length(result$warnings))
    }
  }
  all_results[[name]] <- list(selected = selected, searches = searches, group_count = g$G)
}

# Reconstruct the prior 81-point grid from the same original-implementation selectors.
dat <- scenarios$skewed
g <- aggregate_cv_inputs(dat$x, dat$y, dat$fold, dat$w)
gd <- grouped_as_data(g)
old_selected <- all_results$skewed$selected[1:2]
near_grid <- seq(min(old_selected) - 0.0004, max(old_selected) + 0.0004, length.out = 81L)
broad_grid <- sort(unique(c(exp(seq(log(0.0005), log(1.5), length.out = 161L)),
                            seq(0.0005, 1.5, length.out = 101L))))
grid_rows <- list()
for (kind in c("near", "broad")) {
  values <- if (kind == "near") near_grid else broad_grid
  for (h in values) for (id in implementations) {
    result <- capture_warnings(score(dat, g, gd, id, h))
    grid_rows[[length(grid_rows) + 1L]] <- data.frame(
      grid = kind, bandwidth = fmt(h), implementation = id, objective = fmt(result$value),
      warning_count = length(result$warnings))
  }
}
summary <- do.call(rbind, summary_rows)
trace <- do.call(rbind, trace_rows)
coefficients <- do.call(rbind, coefficient_rows)
curves <- do.call(rbind, curve_rows)
problems <- if (length(problem_rows)) do.call(rbind, problem_rows) else data.frame()
objectives <- do.call(rbind, grid_rows)
all_results$problems <- problems
all_results$session_info <- capture.output(sessionInfo())
saveRDS(all_results, file.path(out_dir, "full_cv_results.rds"))
write.csv(summary, file.path(out_dir, "cv_summary.csv"), row.names = FALSE, na = "NA")
write.csv(trace, file.path(out_dir, "search_trace.csv"), row.names = FALSE, na = "NA")
write.csv(coefficients, file.path(out_dir, "heldout_group_coefficients.csv"),
          row.names = FALSE, na = "NA")
write.csv(curves, file.path(out_dir, "curves.csv"), row.names = FALSE, na = "NA")
write.csv(objectives, file.path(out_dir, "skew_objectives.csv"), row.names = FALSE, na = "NA")

colors <- c("#1B1B1B", "#D55E00", "#0072B2", "#009E73")
svg(file.path(out_dir, "skew_objectives.svg"), width = 11, height = 9)
par(mfrow = c(2, 1), mar = c(4, 4, 3, 1))
for (kind in c("near", "broad")) {
  z <- objectives[objectives$grid == kind, ]
  bx <- unfmt(z$bandwidth)
  by <- unfmt(z$objective)
  lim <- range(by[is.finite(by)])
  plot(range(bx), lim, type = "n", log = if (kind == "broad") "x" else "",
       xlab = "Bandwidth", ylab = "Corrected CV objective",
       main = paste("Skewed synthetic data:", kind, "grid"))
  for (i in seq_along(implementations)) {
    zz <- z[z$implementation == implementations[i], ]
    x <- unfmt(zz$bandwidth)
    y <- unfmt(zz$objective)
    lines(x, y, col = colors[i], lwd = 1.4)
    points(x[!is.finite(y)], rep(lim[1], sum(!is.finite(y))),
           col = colors[i], pch = 4, cex = 0.4)
    abline(v = all_results$skewed$selected[i], col = colors[i], lty = 3)
  }
  legend("topright", legend = c(implementations, "non-finite objective"),
         col = c(colors, "grey40"), lty = c(rep(1, 4), NA),
         pch = c(rep(NA, 4), 4), cex = 0.7, bg = "white")
}
dev.off()
svg(file.path(out_dir, "skew_curves.svg"), width = 9, height = 6)
z <- curves[curves$scenario == "skewed" & curves$bandwidth_type == "selected", ]
x <- unfmt(z$x)
y <- unfmt(z$intercept)
plot(range(x), range(c(y[is.finite(y)], sin(2 * pi * x))),
     type = "n", xlab = "Exposure", ylab = "Response",
     main = "Selected-bandwidth curves and true synthetic signal")
lines(sort(unique(x)), sin(2 * pi * sort(unique(x))), lwd = 2, lty = 2)
for (i in seq_along(implementations)) {
  zz <- z[z$implementation == implementations[i], ]
  lines(unfmt(zz$x), unfmt(zz$intercept), col = colors[i], lwd = 1.5)
}
legend("topright", c("True signal", implementations), col = c("black", colors),
       lty = c(2, rep(1, 4)), cex = 0.75, bg = "white")
dev.off()
cat("Comparisons:", nrow(summary), "failed:", sum(!summary$pass),
    "problematic local groups:", nrow(problems), "\n")
