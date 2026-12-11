#' @title Fits of Species Abundance Distribution Models
#' @description Fits models of the species abundance distribution (SAD) to the abundances of the species, with the functions of the package vegan.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; only the species matrices (\code{specMat}) are used
#' @param which.result the results to use: \code{NULL} (default) for the last, indices of results, or \code{"all"}
#' @details The abundance of a species is its number of individuals. The models are:
#' \describe{
#'   \item{logseries}{Fisher's log-series, with Fisher's \code{alpha} (\code{\link[vegan]{fisherfit}})}
#'   \item{prestonLognormal}{Preston's lognormal, fitted to the octaves of abundance, with the \code{mode} and \code{width} on the log2 scale and the number of species in the modal octave \code{S0} (\code{\link[vegan]{prestondistr}})}
#'   \item{brokenstick, preemption, lognormal, zipf, mandelbrot}{the rank abundance models of \code{\link[vegan]{radfit}}, with their parameters as named there and their \code{AIC}. The broken stick model has no parameters.}
#' }
#' The AIC is given only for the rank abundance models, which are fitted to the same data and can be compared with each other; the log-series and Preston's lognormal are fitted to other data (the number of species and individuals, and the octaves).
#'
#' \code{valid} is \code{FALSE} if the fit failed (its values are then \code{NA}), gave a warning, or has values (parameters or AIC) that are not finite, or if the model has at least as many parameters as there are species. It does not check whether the optimizer converged, as vegan does not report this for all models, nor whether the fit is meaningful (e.g. if all species have one individual). The warnings and error messages of the fitting functions are not shown. Fits fail for few species, e.g. Preston's lognormal for one species or for species of equal abundance.
#' @return A data frame with the columns \code{model}, \code{parameter}, \code{value} and \code{valid}, one row per parameter and AIC; with several results, the rows of all results with a column \code{generation}.
#' @seealso \code{\link{rac}} for the ranked abundances
#' @family summary statistics
#' @example inst/examples/sadFit-help.R
#' @export
sadFit <- function(simu, which.result = NULL) {
  if (!.isSimu(simu)) stop("simu must be an EcoPhyloSim object; for several simulations, use lapply().", call. = FALSE)
  results <- .whichResults(simu, which.result)
  out <- lapply(results, function(i) .sadFit(as.vector(table(simu$Output[[i]]$specMat))))
  if (length(results) == 1) return(out[[1]])
  gens <- modelGenerations(simu$Model)[results]
  out <- do.call(rbind, Map(function(g, d) cbind(generation = g, d), gens, out))
  rownames(out) <- NULL
  out
}

# Model fits to a vector of abundances; one row per parameter and AIC
.sadFit <- function(abundances) {
  fits <- list(
    logseries = list(fit = function(x) vegan::fisherfit(x), values = function(m) c(alpha = m$estimate),
                     names = "alpha"),
    prestonLognormal = list(fit = function(x) vegan::prestondistr(x), values = function(m) stats::coef(m),
                            names = c("mode", "width", "S0")),
    brokenstick = list(fit = function(x) vegan::rad.null(x), values = function(m) c(AIC = stats::AIC(m)), names = "AIC"),
    preemption = list(fit = function(x) vegan::rad.preempt(x), names = c("alpha", "AIC")),
    lognormal = list(fit = function(x) vegan::rad.lognormal(x), names = c("log.mu", "log.sigma", "AIC")),
    zipf = list(fit = function(x) vegan::rad.zipf(x), names = c("p1", "gamma", "AIC")),
    mandelbrot = list(fit = function(x) vegan::rad.zipfbrot(x), names = c("c", "gamma", "beta", "AIC"))
  )
  # the rad.* functions of vegan print the errors that they catch with try() to the connection in option try.outFile
  nullConnection <- file(nullfile(), open = "w")
  on.exit(close(nullConnection))
  op <- options(try.outFile = nullConnection)
  on.exit(options(op), add = TRUE, after = FALSE)
  rows <- lapply(names(fits), function(model) {
    f <- fits[[model]]
    values <- if (is.null(f$values)) function(m) c(stats::coef(m), AIC = stats::AIC(m)) else f$values
    warned <- FALSE
    v <- tryCatch(withCallingHandlers(values(f$fit(abundances)),
                                      warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") }),
                  error = function(e) NULL)
    if (length(v) != length(f$names)) v <- rep(NA_real_, length(f$names))
    nParameters <- sum(f$names != "AIC")
    valid <- !warned && all(is.finite(v)) && nParameters < length(abundances)
    data.frame(model = model, parameter = f$names, value = unname(v), valid = valid)
  })
  do.call(rbind, rows)
}
