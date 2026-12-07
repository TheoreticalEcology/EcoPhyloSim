#' @title Reference Table of Parameters and Summary Statistics
#' @description Runs one simulation for each row of \code{params} and returns the parameters together with summary statistics of the simulations, e.g. as a reference table for approximate Bayesian computation (packages abc or abcrf) or as training data for simulation-based inference.
#' @param params Data frame with one row per simulation; its columns are arguments of \code{\link{createCompletePar}}, e.g. values drawn from a prior.
#' @param fixed List of further arguments of \code{\link{createCompletePar}}, the same for all simulations.
#' @param statistics The statistics of each simulation: a value of the argument \code{statistics} of \code{\link{calculateSummaryStatistics}}, or a function of a simulation that returns a named numeric vector or a data frame with one row per result and the same columns for all simulations (outputs with several values, e.g. abundances, as a list column made with \code{I()}).
#' @param which.result The results used by \code{\link{calculateSummaryStatistics}} (ignored if \code{statistics} is a function); with several results, the table has one row per result.
#' @param parallel,progress As in \code{\link{runSimulationBatch}}.
#' @details All parameter sets are created with \code{\link{createCompletePar}} before the first simulation runs, so that invalid values stop the function at once. If \code{params} has no column \code{seed}, the seeds are drawn from R's random number generator, so that \code{set.seed()} before the call makes the table reproducible, also with \code{parallel}; each row can be rerun with \code{runSimulation(createCompletePar(...))} and its seed. The statistics are computed where the simulation runs, with R's random number generator set again to the seed of the simulation (so that statistics that use random numbers, e.g. those of the set "legacy", differ from those of \code{runSimulation(calculateSummaries = ...)}), and only they are kept in memory.
#'
#' A function given as \code{statistics} that is run on parallel cores must be self-contained (use \code{pkg::fun} for functions of other packages).
#' @return A data frame with the columns of \code{params}, the \code{seed} of each simulation, \code{error} (NA, or the error message of a simulation that failed, whose statistics are NA) and the statistics. If the statistics of the simulations cannot be combined into one data frame, a list with a warning.
#' @seealso \code{\link{calculateSummaryStatistics}}; the vignette "EcoPhyloSim user guide" (\code{vignette("PhyloSimManual", package = "EcoPhyloSim")}) has an example with the package abc. \code{simulateReferenceTable()} replaces the deprecated functions \code{\link{runPhylosimAnalysis}} and \code{\link{rejectionSample}}.
#' @family simulation
#' @family summary statistics
#' @example /inst/examples/referenceTable-help.R
#' @export
simulateReferenceTable <- function(params, fixed = list(), statistics = "descriptive", which.result = NULL,
                                   parallel = FALSE, progress = TRUE) {
  checkmate::assert_data_frame(params, min.rows = 1)
  checkmate::assert_list(fixed, names = "unique")
  both <- intersect(names(params), names(fixed))
  if (length(both)) stop("Given both in params and in fixed: ", paste(both, collapse = ", "), call. = FALSE)
  row <- function(i) lapply(as.list(params[i, , drop = FALSE]), function(v) if (is.list(v)) v[[1]] else v)
  pars <- lapply(seq_len(nrow(params)), function(i) do.call(createCompletePar, c(fixed, row(i))))
  statFun <- if (is.function(statistics)) statistics else
    function(simu) calculateSummaryStatistics(simu, which.result = which.result, statistics = statistics)
  strip <- function(simu) {
    localSeed(simu$Model$seed)
    s <- statFun(simu)
    if (is.data.frame(s)) s else as.data.frame(as.list(s))
  }
  out <- runSimulationBatch(pars, parallel = parallel, strip = strip, onError = "NA", progress = progress)
  id <- params
  id$seed <- as.integer(vapply(pars, function(p) p$seed, numeric(1)))
  ok <- vapply(out, is.data.frame, logical(1))
  id$error <- vapply(seq_along(out), function(i) if (ok[i]) NA_character_ else
    paste(as.character(attr(out[[i]], "error")), collapse = ""), character(1))
  if (!any(ok)) return(id)
  .bindRows(out, id = id)
}

# deprecation of the ABC functions (#212)
.abcDeprecated <- function(name) .warnOnce(paste0("abc_", name), name, "() is deprecated and will be removed in version 0.4; ",
                                           "use simulateReferenceTable() and the packages abc or abcrf instead.")
