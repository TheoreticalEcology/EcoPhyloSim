#' @title Deprecated: Phylogenetic Dispersion of Several Simulations
#' @description Deprecated; use \code{\link{phylogeneticDispersion}}, e.g. with \code{lapply()} over simulations and plot sizes; \code{calculatePhylogeneticDispersion()} will be removed in version 0.4. Since version 0.3.3, it returns the p-values of \code{phylogeneticDispersion()} with its neutral null model, which accounts for dispersal limitation, for one simulation or a list of simulations, e.g. from \code{\link{runSimulationBatch}}, and for several plot sizes.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, or a list of them, e.g. an \code{\link{EcoPhyloSimList}}.
#' @param plotSize integer or vector of integers, edge length(s) of the sample plots.
#' @param nPlots integer, number of sample plots per simulation and plot size.
#' @param nRep integer, number of null communities (at least 2).
#' @param type string; only "PhylMeta" (default) is supported since version 0.3.3. "PhylSample", "PhylPool" and "SamplePool" give an error.
#' @param reduce,fun deprecated and ignored (they had no effect before either).
#' @param plotlengths,plots,replicates deprecated names of \code{plotSize}, \code{nPlots} and \code{nRep}.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used. You can choose one or several results (e.g. which.result = c(1, 2)), or use all results with which.result = "all".
#' @details For each simulation, 10 neutral simulations of its size are run once and used for all plot sizes and results (see \code{nullSimu} in \code{\link{phylogeneticDispersion}}), so the function takes much longer than in earlier versions. The p-values differ from those of earlier versions; see \code{\link{nullModel}}. \cr\cr The output has length max(which.result), by default the number of recorded results; elements of results not requested are NULL.
#' @return A nested list of p-values: \code{output[[t]][[n]]} is, for result \code{t} and simulation \code{n}, a list named by plot size with a vector of one p-value per sample plot for each size in \code{plotSize}; plots with a single species get NA. For a single simulation, \code{n} is 1. The results of several simulations can be plotted with \code{\link{plotPhylogeneticDispersion}}.
#' @seealso \code{\link{phylogeneticDispersion}}, which replaces this function; \code{\link{nullModel}} for one simulation and plot size.
#' @example /inst/examples/phylogeneticDispersion-help.R
#'
#' @export
calculatePhylogeneticDispersion <- function(simu, plotSize = 10,  nPlots = 200, nRep = 500, type = "PhylMeta",  which.result = NULL, reduce, fun,
                                            plotlengths, plots, replicates){
  if (.firstWarning("calculatePhylogeneticDispersion"))
    .Deprecated("phylogeneticDispersion", old = "calculatePhylogeneticDispersion",
                msg = paste("calculatePhylogeneticDispersion() is deprecated and will be removed in version 0.4; use phylogeneticDispersion().",
                            "Since version 0.3.3, it uses the neutral null model of phylogeneticDispersion()."))
  plotSize <- renamedArg(plotSize, plotlengths, missing(plotSize), missing(plotlengths), "plotSize", "plotlengths")
  nPlots <- renamedArg(nPlots, plots, missing(nPlots), missing(plots), "nPlots", "plots")
  nRep <- renamedArg(nRep, replicates, missing(nRep), missing(replicates), "nRep", "replicates")
  .checkLegacyDispersion(type = type)
  if (!missing(reduce) || !missing(fun))
    .warnOnce("calculatePhylogeneticDispersion.reduce", "calculatePhylogeneticDispersion(): reduce and fun are deprecated and ignored.")
  if (.isSimu(simu)) simu = list(simu)
  times <- .whichResults(simu[[1]], which.result)

  pValues = list()
  for (i in times) pValues[[i]] <- list()
  for (k in seq_along(simu)) {
    # check the simulation before the neutral simulations are run
    checkmate::assert_count(nPlots, positive = TRUE)
    checkmate::assert_int(nRep, lower = 2)
    checkmate::assert_integerish(plotSize, lower = 1, upper = min(dim(simu[[k]]$Output[[1]]$specMat)), any.missing = FALSE)
    for (i in times) .cophenetic(.dropFossil(simu[[k]]$Output[[i]]$phylogeny))
    # the neutral simulations are run once per simulation, for all results and plot sizes
    nullSimu <- .neutralSimulations(simu[[k]], modelGenerations(simu[[k]]$Model)[times], nSim = 10)
    for (i in times) {
      pval <- lapply(plotSize, function(size)
        phylogeneticDispersion(simu[[k]], which.result = i, plotSize = size, nPlots = nPlots,
                               nRep = nRep, nullSimu = nullSimu)$p)
      names(pval) <- plotSize
      pValues[[i]][[k]] <- pval
    }
  }
  return(pValues)
}




