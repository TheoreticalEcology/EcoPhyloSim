
#' @title Summary Statistics of a Simulation
#' @description Calculates summary statistics of one or several results of a simulation of class "EcoPhyloSim".
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}.
#' @param which.result Integer or integer vector, the results (recorded generations) to use; by default (NULL), the last result; "all" uses all results.
#' @param statistics Character, "descriptive" (the default) for all statistics listed in Details, or a vector of their names.
#' @param strict Deprecated. Use \code{complete.cases()} on the returned data frame instead.
#' @param simulation Deprecated name of \code{simu}.
#' @details The descriptive set contains the following statistics, which describe the community and use no random numbers:
#' \describe{
#'   \item{richness}{Number of species.}
#'   \item{shannon}{Shannon index of the species abundances, \code{-sum(p * log(p))}.}
#'   \item{conspecificNeighbors}{Share of the 4 neighbors of a cell (torus) that belong to the same species.}
#'   \item{corTraitEnv}{Correlation between the environmental trait of the individuals and the environment of their cells; NA if the environment is constant.}
#'   \item{colless}{Yule-normalized Colless index of the extant species (see \code{\link{collessImbalance}}); NA for fewer than 3 species.}
#'   \item{gamma}{Gamma statistic of the extant species (see \code{\link[ape]{gammaStat}}); NA for fewer than 3 species.}
#'   \item{meanSpeciesAge}{Mean age of the species in generations, estimated from the species IDs: IDs are counted up at each speciation, so the age of species i at generation G is approximately \code{G * (1 - i / max(ID))}, assuming a constant rate of speciation. NA if only one species is left.}
#' }
#' corTraitEnv is NA without traits (\code{\link{NeutralMod}}), and the phylogenetic statistics and meanSpeciesAge without a phylogeny (one species, or \code{NeutralMod}). For the phylogenetic statistics, the tree contains the extant species, and polytomies are resolved with \code{ape::multi2di(random = FALSE)}. The vignette "EcoPhyloSim model: processes and community patterns" (\code{vignette("ModelDescription", package = "EcoPhyloSim")}) shows how these statistics respond to the processes of the model.
#'
#' If \code{calculateSummaries = TRUE} in \code{\link{createCompletePar}}, \code{\link{runSimulation}} stores the descriptive statistics of the last result in its element \code{summaries} of \code{$Output}.
#' @return A data frame with one row per result: the name of the result in \code{$Output} (\code{result}), its \code{generation}, and one column per statistic.
#' @seealso \code{summary()} of a simulation (see \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}) for a short overview, and \code{\link{runSimulationBatch}} with \code{statistics} for the statistics of many simulations.
#' @family summary statistics
#' @example /inst/examples/summaryStatistics-help.R
#' @export
calculateSummaryStatistics <- function(simu, which.result = NULL, statistics = "descriptive", strict, simulation) {
  simu <- renamedArg(simu, simulation, missing(simu), missing(simulation), "simu", "simulation")
  which.result <- .whichResults(simu, which.result)
  statistics <- .checkStatistics(statistics)
  gens <- modelGenerations(simu$Model)
  rows <- lapply(which.result, function(i) {
    stats <- lapply(.descriptiveStats[statistics], function(f) f(simu$Output[[i]], gens[i]))
    data.frame(result = .resultNames(simu, i),
               generation = gens[i], stats, check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  if (!missing(strict)) {
    .warnOnce("strict", "Argument 'strict' is deprecated; use complete.cases() on the result instead.")
    if (isTRUE(strict)) out <- out[stats::complete.cases(out), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

# tree of the extant species of a result, with polytomies resolved; NULL for fewer than 3 species
.extantTree <- function(result) {
  if (!inherits(result$phylogeny, "phylo")) return(NULL)
  phylo <- tryCatch(ape::multi2di(ape::keep.tip(result$phylogeny, paste0("s", unique(c(result$specMat)))),
                                  random = FALSE), error = function(e) NULL)
  if (is.null(phylo) || ape::Ntip(phylo) < 3) NULL else phylo
}

# statistics of the descriptive set (#203), each a function of one result and its generation;
# the same definitions as the indicators of the vignette "EcoPhyloSim model" (data-raw/model-behavior)
.descriptiveStats <- list(
  richness = function(result, generation) length(unique(c(result$specMat))),
  shannon = function(result, generation) {
    p <- as.vector(table(result$specMat)) / length(result$specMat)
    -sum(p * log(p))
  },
  conspecificNeighbors = function(result, generation) .sameSpecies(result$specMat, 1), # as spatialAggregation() at distance 1
  corTraitEnv = function(result, generation) {
    if (is.null(result$traitMat) || is.null(result$envMat)) return(NA_real_) # e.g. NeutralMod()
    suppressWarnings(stats::cor(c(result$traitMat), c(result$envMat)))
  },
  colless = function(result, generation) {
    phylo <- .extantTree(result)
    if (is.null(phylo)) NA_real_ else tryCatch(.collessIndex(phylo, norm = "yule"), error = function(e) NA_real_)
  },
  gamma = function(result, generation) {
    phylo <- .extantTree(result)
    if (is.null(phylo)) NA_real_ else tryCatch(ape::gammaStat(phylo), error = function(e) NA_real_)
  },
  meanSpeciesAge = function(result, generation) {
    if (!inherits(result$phylogeny, "phylo")) return(NA_real_)
    id <- as.integer(names(table(result$specMat)))
    mean(generation * (1 - id / max(as.integer(sub("s", "", result$phylogeny$tip.label)), id)))
  }
)

# names of the statistics selected by the argument statistics of calculateSummaryStatistics()
.checkStatistics <- function(statistics) {
  if (identical(statistics, "descriptive")) return(names(.descriptiveStats))
  checkmate::assert_subset(statistics, names(.descriptiveStats), empty.ok = FALSE)
  statistics
}
