#' @title Deprecated: Phylogenetic Dispersion of Local Plots Compared with a Null Model
#' @description Deprecated; use \code{\link{phylogeneticDispersion}}; \code{nullModel()} will be removed in version 0.4. Since version 0.3.3, \code{nullModel()} returns the p-values of \code{phylogeneticDispersion()}, whose default null model is that of \code{nullModel()}: null communities drawn from the abundances in the whole grid.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, e.g. from \code{\link{runSimulation}} or an element of the list returned by \code{\link{runSimulationBatch}}. For several simulations, use \code{lapply()} with \code{\link{phylogeneticDispersion}}.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param abundance logical; only FALSE (default) is supported since version 0.3.3. TRUE (null communities drawn from the abundances in the sample plots) gives an error.
#' @param plotSize edge length (in grid cells) of the square plots drawn within the metacommunity
#' @param nPlots number of plots drawn within the metacommunity
#' @param nRep number of null communities (at least 2)
#' @param fun string; only "mpd" (default) is supported since version 0.3.3. "pd" gives an error.
#' @param localPlotSize,numberOfPlots,repetitions deprecated names of \code{plotSize}, \code{nPlots} and \code{nRep}.
#' @return A numeric vector with the p-value of each local plot, column \code{p} of \code{\link{phylogeneticDispersion}} with \code{null = "metacommunity"} and \code{abundanceWeighted = TRUE}. Small values indicate that the species of the plot are more closely related than expected (phylogenetic clustering), values near 1 that they are more distantly related (overdispersion). Plots with a single species get NA.
#' @details \code{nullModel(simu, which.result, plotSize = s, nPlots = n, nRep = r)} is \code{phylogeneticDispersion(simu, which.result, plotSize = s, nPlots = n, nRep = r)$p}. The null model is the same as in earlier versions, but the p-values are computed as \eqn{(1 + k) / (1 + m)}{(1 + k) / (1 + m)} instead of \eqn{k / m}{k / m}, where \eqn{k}{k} of \eqn{m}{m} null values are at most the observed one; null communities with a single species are left out, and with fewer than two others p is NA. \code{nRep} must be at least 2. Random numbers are drawn with R's random number generator; use \code{set.seed()} for reproducible results.
#' @seealso \code{\link{phylogeneticDispersion}}, which replaces this function, and \code{\link{plotPhylogeneticDispersion}} to plot its results for several simulations and plot sizes.
#' @example /inst/examples/nullModel-help.R
#' @export
nullModel <- function(simu, which.result=NULL, abundance = FALSE, plotSize, nPlots, nRep, fun="mpd",
                      localPlotSize, numberOfPlots, repetitions){
  if (.firstWarning("nullModel"))
    .Deprecated("phylogeneticDispersion", old = "nullModel",
                msg = paste("nullModel() is deprecated and will be removed in version 0.4; use phylogeneticDispersion().",
                            "Since version 0.3.3, it uses the default null model of phylogeneticDispersion()."))
  plotSize <- renamedArg(plotSize, localPlotSize, missing(plotSize), missing(localPlotSize), "plotSize", "localPlotSize")
  nPlots <- renamedArg(nPlots, numberOfPlots, missing(nPlots), missing(numberOfPlots), "nPlots", "numberOfPlots")
  nRep <- renamedArg(nRep, repetitions, missing(nRep), missing(repetitions), "nRep", "repetitions")
  .checkLegacyDispersion(abundance = abundance, fun = fun)
  checkmate::assert_count(plotSize, positive = TRUE)
  which.result <- .whichResult(simu, which.result) # a single result, as before
  if (!.isSimu(simu)) simu <- structure(simu, class = c("EcoPhyloSim", class(simu))) # also simulations without class, as before 0.3.3
  phylogeneticDispersion(simu, which.result = which.result, plotSize = plotSize, nPlots = nPlots, nRep = nRep)$p
}

# options of nullModel() and calculatePhylogeneticDispersion() that phylogeneticDispersion() does not have (#204)
.checkLegacyDispersion <- function(abundance = FALSE, fun = "mpd", type = "PhylMeta") {
  removed <- function(what, hint = "") stop(what, " is no longer supported since version 0.3.3; ",
                                 "use phylogeneticDispersion() (", hint, "null = \"neutral\" accounts for dispersal limitation), or an earlier version of EcoPhyloSim.",
                                 call. = FALSE)
  if (!isFALSE(abundance)) removed("abundance = TRUE")
  if (!identical(fun, "mpd")) removed(paste0("fun = \"", fun, "\""), "metric = \"pd\", whose null communities keep the number of species of the plot; ")
  if (!identical(type, "PhylMeta")) removed(paste0("type = \"", type, "\""))
}

