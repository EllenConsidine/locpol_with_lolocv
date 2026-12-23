# Plot finite objectives and non-finite locations in separate panels.
arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
out_dir <- Sys.getenv("LLKR_CENTERED_RESULTS_DIR")
if (!nzchar(out_dir)) out_dir <- file.path(script_dir, "centered_cv_results")
out_file <- file.path(out_dir, "skew_objectives_and_missing.svg")
if (file.exists(out_file)) stop("Refusing to overwrite previous plot.")
grids <- read.csv(file.path(out_dir, "skew_objectives.csv"))
selected <- readRDS(file.path(out_dir, "full_cv_results.rds"))$skewed$selected
ids <- names(selected)
colors <- c("#1B1B1B", "#D55E00", "#0072B2", "#009E73")
svg(out_file, width = 12, height = 9)
par(mfrow = c(2, 2), mar = c(4, 5, 3, 1))
for (kind in c("near", "broad")) {
  z <- grids[grids$grid == kind, ]
  logscale <- if (kind == "broad") "x" else ""
  lim <- range(z$objective[is.finite(z$objective)])
  plot(range(z$bandwidth), lim, type = "n", log = logscale,
       xlab = "Bandwidth", ylab = "Corrected CV objective", main = paste(kind, "grid"))
  for (i in seq_along(ids)) {
    one <- z[z$implementation == ids[i], ]
    lines(one$bandwidth, one$objective, col = colors[i], lwd = 1.2)
    abline(v = selected[i], col = colors[i], lty = 3)
  }
  legend("topright", ids, col = colors, lty = 1, cex = 0.6, bg = "white")
  plot(range(z$bandwidth), c(0.5, 4.5), type = "n", log = logscale, yaxt = "n",
       xlab = "Bandwidth", ylab = "", main = "Non-finite objective locations")
  axis(2, at = 1:4, labels = c("A child", "B grouped", "C child", "D grouped"), las = 1)
  for (i in seq_along(ids)) {
    one <- z[z$implementation == ids[i], ]
    missing <- !is.finite(one$objective)
    points(one$bandwidth[missing], rep(i, sum(missing)), col = colors[i], pch = 4, cex = 0.55)
    abline(v = selected[i], col = colors[i], lty = 3)
  }
}
dev.off()
