# Synthetic fixture and saved MPFR values only; uses the installed candidate package.
args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(args) != 1L) stop("Run with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", args), mustWork = TRUE))
script_dir <- dirname(here)
source(file.path(script_dir, "centered_cv_helpers.R"))
fixture <- readRDS(file.path(here, "synthetic_reference_fixture.rds"))
library(locpol.with.lolocv)
pkg <- asNamespace("locpol.with.lolocv")
inputs <- get(".llkr_inputs", pkg)
aggregate_exact <- get(".llkr_aggregate", pkg)
cv_eval <- get(".llkr_centered_cv", pkg)
checks <- 0L
compare <- function(label, reference, candidate) {
  result <- numeric_comparison(reference, candidate)
  checks <<- checks + 1L
  if (!result$pass) stop(label, ": max_abs=", result$max_abs,
                         " reference_missing=", result$missing_ref,
                         " candidate_missing=", result$missing_candidate)
}
for (name in names(fixture$scenarios)) {
  cat("Production fixture:", name, "\n")
  dat <- fixture$scenarios[[name]]
  child <- inputs(dat$x, dat$y, dat$w, dat$fold)
  group <- aggregate_exact(child)
  first <- match(seq_len(group$G), group$mapping)
  saved <- fixture$coefficients[fixture$coefficients$scenario == name, ]
  for (h_text in unique(saved$bandwidth)) {
    h <- as.numeric(h_text)
    a <- cv_eval(child, h)
    b <- cv_eval(group, h)
    compare(paste(name, "heldout intercept"), a$beta0[first], b$beta0)
    compare(paste(name, "heldout slope"), a$beta1[first], b$beta1)
    compare(paste(name, "heldout status"), a$status[first], b$status)
    compare(paste(name, "corrected objective"), a$score, (group$G*b$score+group$A)/group$n)
    for (id in c("C_centered_child", "D_centered_group")) {
      expected <- saved[saved$bandwidth == h_text & saved$implementation == id, ]
      if (nrow(expected) != group$G || any(expected$group != seq_len(group$G)) ||
          any(as.numeric(expected$exposure) != group$x) || any(expected$fold != group$loc))
        stop("Fixture group keys changed: ", name)
      current <- if (id == "C_centered_child") a else b
      index <- if (id == "C_centered_child") first else seq_len(group$G)
      compare(paste(name, id, "saved intercept"), as.numeric(expected$intercept), current$beta0[index])
      compare(paste(name, id, "saved slope"), as.numeric(expected$slope), current$beta1[index])
      compare(paste(name, id, "saved status"), expected$status, current$status[index])
    }
  }
  searches <- list()
  for (aggregation in c("none", "exact")) {
    id <- if (aggregation == "none") "C_centered_child" else "D_centered_group"
    result <- capture_warnings(regCVBwSelC(dat$x, dat$y, dat$fold, 1, weig = dat$w,
                                           solver = "centered", aggregation = aggregation,
                                           diagnostics = TRUE))$value
    searches[[aggregation]] <- result
    prior <- fixture$prior_searches[[name]]$searches[[id]]$result
    compare(paste(name, id, "selected bandwidth"), prior$minimum, result$bandwidth)
    compare(paste(name, id, "selected objective"), prior$objective, result$diagnostics$selected$objective)
    trace <- fixture$trace[fixture$trace$scenario == name & fixture$trace$implementation == id, ]
    compare(paste(name, id, "optimizer bandwidth trace"),
            as.numeric(trace$bandwidth), result$diagnostics$trace$bandwidth)
    compare(paste(name, id, "optimizer objective trace"),
            as.numeric(trace$objective), result$diagnostics$trace$objective)
    for (i in seq_len(nrow(trace))) {
      z <- cv_eval(if (aggregation == "none") child else group, as.numeric(trace$bandwidth[i]))
      score <- if (aggregation == "none") z$score else (group$G*z$score+group$A)/group$n
      compare(paste(name, id, "saved trace"), as.numeric(trace$objective[i]), score)
    }
    for (kind in c("selected", "centered_child_fixed")) {
      expected <- fixture$curves[fixture$curves$scenario == name &
                                   fixture$curves$implementation == id &
                                   fixture$curves$bandwidth_type == kind, ]
      fit <- suppressWarnings(locPolSmootherC(dat$x, dat$y, as.numeric(expected$x),
                           as.numeric(expected$bandwidth[1]), 1, gaussK, DET = TRUE,
                           weig = dat$w, solver = "centered", aggregation = aggregation))
      compare(paste(name, id, kind, "curve intercept"), as.numeric(expected$intercept), fit$beta0)
      compare(paste(name, id, kind, "curve slope"), as.numeric(expected$slope), fit$beta1)
    }
  }
  compare(paste(name, "selected bandwidth child/group"), searches$none$bandwidth, searches$exact$bandwidth)
  compare(paste(name, "selected objective child/group"), searches$none$diagnostics$selected$objective,
          searches$exact$diagnostics$selected$objective)
  xe <- seq(min(dat$x), max(dat$x), length.out = 100L)
  for (h in unique(c(searches$none$bandwidth, searches$exact$bandwidth))) {
    a <- suppressWarnings(locPolSmootherC(dat$x, dat$y, xe, h, 1, gaussK, DET = TRUE,
                                          weig = dat$w, solver = "centered"))
    b <- suppressWarnings(locPolSmootherC(dat$x, dat$y, xe, h, 1, gaussK, DET = TRUE,
                                          weig = dat$w, solver = "centered", aggregation = "exact"))
    for (field in c("beta0", "beta1", "den")) compare(paste(name, "final", field), a[[field]], b[[field]])
    compare(paste(name, "final status"), attr(a, "llkr_diagnostics")$fit_status,
            attr(b, "llkr_diagnostics")$fit_status)
  }
}
for (i in seq_len(nrow(fixture$mpfr_2048))) {
  p <- fixture$mpfr_2048[i, ]
  dat <- fixture$scenarios[[p$scenario]]
  index <- which(dat$x == as.numeric(p$x) & dat$fold == p$fold)[1]
  child <- inputs(dat$x, dat$y, dat$w, dat$fold)
  group <- aggregate_exact(child)
  a <- cv_eval(child, as.numeric(p$bandwidth))
  b <- cv_eval(group, as.numeric(p$bandwidth))
  ref <- c(p$mpfr_2048_intercept, p$mpfr_2048_slope)
  compare("saved MPFR child", ref, c(a$beta0[index], a$beta1[index]))
  compare("saved MPFR group", ref, c(b$beta0[group$mapping[index]], b$beta1[group$mapping[index]]))
}

# Four combinations in a well-conditioned nonlinear synthetic example.
set.seed(191)
x <- rep(seq(0, 1, length.out = 25), each = 3)
y <- sin(4*x) + rnorm(length(x), sd = 0.1)
w <- runif(length(x), 0.5, 2)
fold <- rep(seq_len(25), each = 3)
results <- list()
for (s in c("legacy", "centered")) for (a in c("none", "exact")) {
  id <- paste(s, a)
  search <- regCVBwSelC(x, y, fold, 1, weig = w, solver = s, aggregation = a, diagnostics = TRUE)
  fit <- locPolSmootherC(x, y, seq(0, 1, length.out = 30), 0.3, 1, gaussK, DET = TRUE,
                         weig = w, solver = s, aggregation = a)
  results[[id]] <- list(search = search, fit = fit)
}
for (id in names(results)[-1]) {
  compare(paste(id, "bandwidth"), results[[1]]$search$bandwidth, results[[id]]$search$bandwidth)
  compare(paste(id, "objective"), results[[1]]$search$diagnostics$selected$objective,
          results[[id]]$search$diagnostics$selected$objective)
  for (field in c("beta0", "beta1", "den"))
    compare(paste(id, field), results[[1]]$fit[[field]], results[[id]]$fit[[field]])
}
default <- regCVBwSelC(x, y, fold, 1, weig = w)
stopifnot(identical(default, regCVBwSelC(x, y, fold, 1, weig = w,
                                        solver = "legacy", aggregation = "none")))
stopifnot(identical(locPolSmootherC(x, y, c(.2, .8), .3, 1, gaussK, weig = w),
                    locPolSmootherC(x, y, c(.2, .8), .3, 1, gaussK, weig = w,
                                    solver = "legacy", aggregation = "none")))

# Registered ten-argument legacy adapter agrees with explicitly unique folds.
loo <- looLocPolSmootherC(x, y, .3, 1, gaussK, weig = w)
fold_fit <- .C("looLocPolSmootherFolds", as.double(x), as.double(y), as.double(w),
               as.integer(length(x)), as.double(.3), as.integer(1), as.integer(selKernel(gaussK)),
               as.integer(FALSE), as.integer(seq_along(x)), den = double(length(x)),
               beta = double(2 * length(x)), PACKAGE = "locpol.with.lolocv")
compare("legacy leave-one-out adapter", as.numeric(as.matrix(loo[, c("beta0", "beta1")])), fold_fit$beta)
for (i in c(1L, 10L, 30L, 50L, 75L)) {
  keep <- seq_along(x) != i
  design <- cbind(1, x[keep] - x[i])
  reference <- lm.wfit(design, y[keep], w[keep] * dnorm((x[keep] - x[i])/.3))$coefficients
  compare("legacy leave-one-out weighted QR", reference, c(loo$beta0[i], loo$beta1[i]))
}

status_case <- function(x, y, w, x0, h, expected) {
  fit <- suppressWarnings(locPolSmootherC(x, y, x0, h, 1, gaussK, DET = TRUE,
                                         weig = w, solver = "centered"))
  stopifnot(identical(attr(fit, "llkr_diagnostics")$fit_status, as.integer(expected)))
}
status_case(c(0,1), c(0,1), c(0,0), 0, 1, 1)
status_case(c(0,1), c(0,1), c(1,1), 1000, .1, 2)
status_case(c(0,0), c(0,1), c(1,1), 0, 1, 3)
status_case(c(0,1e-100), c(0,1e308), c(1,1), 0, 1, 4)
failed_search <- suppressWarnings(try(regCVBwSelC(c(0,1), c(0,1), c(1,1), 1,
                                                   solver="centered"), silent=TRUE))
stopifnot(inherits(failed_search, "try-error"),
          grepl("no_positive_weight=", as.character(failed_search), fixed=TRUE))
stopifnot(inherits(try(locPolSmootherC(x,y,.5,.3,1,function(z) dnorm(z),
                                       solver="centered"), silent=TRUE), "try-error"))
stopifnot(inherits(try(regCVBwSelC(x,y,fold,2,solver="centered"), silent=TRUE), "try-error"))
cat("Production synthetic comparisons passed:", checks, "\n")
