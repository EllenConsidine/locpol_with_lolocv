%%

\name{regCVBwSelC}
\alias{regCVBwSelC}
\title{ Cross Validation Bandwidth selector. }
\description{
  Implements Cross validation bandwidth selector for the regression function.
}
\usage{
regCVBwSelC(x, y, loc, deg, kernel=gaussK, weig=rep(1,length(y)),
interval=.lokestOptInt, solver="legacy", aggregation="none",
diagnostics=FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
	\item{x}{ x covariate values. }
	\item{y}{ y response values. }
	\item{loc}{ Fold labels; all observations with the same label are held out together. }
	\item{deg}{ degree of the local polynomial. }
	\item{kernel}{ Kernel used to perform the estimation, see \code{\link{Kernels}}. }
	\item{weig}{ Vector of weights for observations.}
	\item{interval}{ An interval where to look for the bandwidth. }
	\item{solver}{ \code{"legacy"} (default) or \code{"centered"}. }
	\item{aggregation}{ \code{"none"} (default) or exact exposure-and-fold aggregation
	with the original weighted CV objective restored. }
	\item{diagnostics}{ Return the objective trace and numerical status counts when true. }
}
\details{
	Computes the weighted ASE for every bandwidth returning the minimum.
The function is implemented by means of a C function that computes for a
single bandwidth the ASE, and a call to \code{optimise} on a given interval.
The opt-in solver and aggregation modes require degree one and \code{gaussK}.
Centered fits use the direct Gaussian kernel, two-pass weighted centered
moments, and long-double accumulators. The objective remains normalized by
the original observation count. Status counts in the trace represent
original observations, not the number of aggregated groups. Non-finite
objectives are handled by \code{optimise} as before; an opt-in search stops
if its selected objective is non-finite.
}
\value{
	A numeric bandwidth, or with \code{diagnostics=TRUE} a list containing
	\code{bandwidth} and \code{diagnostics}, including the interval, objective
	trace, non-finite-objective count and selected objective.
}
\references{
Fan, J. and Gijbels, I.
\emph{ Local polynomial modelling and its applications\/}.
Chapman & Hall, London (1996).

H\"ardle W.(1990)
\emph{ Smoothing techniques}.
Springer Series in Statistics, New York (1991).

Wand, M.~P. and Jones, M.~C.
\emph{ Kernel smoothing\/}.
Chapman and Hall Ltd., London (1995).
}
\author{ Jorge Luis Ojeda Cabrera.
}
\seealso{ \code{\link{thumbBw}}, \code{\link{pluginBw}}.
}

\examples{
	size <- 200
	sigma <- 0.25
	deg <- 1
	kernel <- EpaK
	xeval <- 0:100/100
	regFun <- function(x) x^3
	x <- runif(size)
	y <- regFun(x) + rnorm(x, sd = sigma)
	d <- data.frame(x, y)
	cvBwSel <- regCVBwSelC(d$x,d$y, seq_along(d$x), deg, kernel, interval = c(0, 0.25))
	thBwSel <- thumbBw(d$x, d$y, deg, kernel)
	piBwSel <- pluginBw(d$x, d$y, deg, kernel)
	est <- function(bw, dat, x) return(locPolSmootherC(dat$x,dat$y, x, bw, deg,
					kernel)$beta0)
	ise <- function(val, est) return(sum((val - est)^2 * xeval[[2]]))
	plot(d$x, d$y)
	trueVal <- regFun(xeval)
	lines(xeval, trueVal, col = "red")
	xevalRes <- est(cvBwSel, d, xeval)
	cvIse <- ise(trueVal, xevalRes)
	lines(xeval, xevalRes, col = "blue")
	xevalRes <- est(thBwSel, d, xeval)
	thIse <- ise(trueVal, xevalRes)
	xevalRes <- est(piBwSel, d, xeval)
	piIse <- ise(trueVal, xevalRes)
	lines(xeval, xevalRes, col = "blue", lty = "dashed")
	res <- rbind(	bw = c(cvBwSel, thBwSel, piBwSel),
					ise = c(cvIse, thIse, piIse) )
	colnames(res) <- c("CV", "th", "PI")
	res
}
\keyword{ nonparametric }
\keyword{ smooth }
