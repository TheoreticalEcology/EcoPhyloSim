#' @title Phylogenetic Dispersion of Local Plots Compared with a Null Model
#' @description Compares the mean pairwise phylogenetic distance (MPD) or the phylogenetic diversity (PD) of the species in random local plots of one simulation result with that of null communities drawn at random from the species abundances.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, e.g. from \code{\link{runSimulation}} or an element of the list returned by \code{\link{runSimulationBatch}}. For a list of simulations, see \code{\link{calculatePhylogeneticDispersion}}.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param abundance Logical, determining whether the null communities are drawn from the abundances of the species in all sample plots together (TRUE) or in the whole community (FALSE, default).
#' @param localPlotSize edge length (in grid cells) of the square plots drawn within the metacommunity
#' @param numberOfPlots number of plots drawn within the metacommunity
#' @param repetitions number of generated null model plots
#' @param fun String, phylogenetic measure that is used. Possible inputs are "mpd" (\code{\link[picante]{mpd}}) and "pd" (\code{\link[picante]{pd}}). 
#' @return A numeric vector with a p-value for each local plot: the share of null communities whose MPD (or PD) is at most that of the plot. Small values indicate that the species of the plot are more closely related than expected (phylogenetic clustering), values near 1 that they are more distantly related (overdispersion). With fun = "mpd", plots with a single species have no MPD and get NA; null communities with a single species are left out of the null distribution, and if all of them have a single species (e.g. with localPlotSize = 1), all p-values are NA.
#' @details The local plots are drawn with \code{\link{localPlots}}; each null community has as many individuals as a local plot (\code{localPlotSize^2}), drawn from a multinomial distribution with the species abundances as probabilities. MPD is weighted by abundance (see \code{\link[picante]{mpd}}). The plots and null communities are drawn with R's random number generator; use \code{set.seed()} for reproducible results.
#' @seealso \code{\link{calculatePhylogeneticDispersion}} for several simulations and plot sizes, and \code{\link{plotPhylogeneticDispersion}} to plot its results.
#' @family phylogeny
#' @example /inst/examples/nullModel-help.R
#' @export
nullModel <- function(simu, which.result=NULL, abundance = FALSE, localPlotSize, numberOfPlots, repetitions, fun="mpd"){
  checkmate::assert_count(localPlotSize, positive = TRUE)
  comMat <- localPlots(simu=simu, which.result=which.result, plotSize = localPlotSize, nPlots = numberOfPlots, community = T)$communityTable # create community matrix from local communities (requires PhyloSim)
  
  
  which.result <- .whichResult(simu, which.result)
  simu <- simu$Output[[which.result]]
  phylogeny <- simu$phylogeny
  speciesMatrix <- simu$specMat
  
  extantPhyloCophen <- .cophenetic(.dropFossil(phylogeny)) # distance matrix of the extant species
  phylogeny$root.edge <- 0 # fixes #176 (picante::pd() needs a rooted tree, also with a root polytomy)
  
  # calculate fun for "real matrix"
  ifelse (fun == "mpd", observedMPD <- picante::mpd(samp = comMat, dis = extantPhyloCophen, abundance.weighted = T),
          ifelse(fun == "pd", observedMPD <- picante::pd(samp = comMat, phylogeny)$PD, stop("wrong dist argument")))
  
  
  # calculate abundances of species in metacommunity
  
  ifelse(abundance==FALSE, metaabundance <- table(speciesMatrix),
         ifelse(abundance==TRUE, metaabundance <- colSums(comMat), stop("wrong abundance argument") ))
  
  
  if(abundance==FALSE) names(metaabundance) <- paste("s", names(metaabundance), sep="") # set names equal to those in the local communities and the distance matrix
  
  
  distribution <- rmultinom(n = repetitions, size=localPlotSize^2,  prob=metaabundance) # fixes #132 (null plots with localPlotSize^2 individuals, as comMat)
  
  if(fun == "mpd"){
  NullDistribution <- picante::mpd(samp = t(distribution), dis = extantPhyloCophen, abundance.weighted = T) # calculate mpd for null matrix
  }
  else{
   NullDistribution<- picante::pd(samp=t(distribution), tree= phylogeny)$PD
  }
   
  if (all(is.na(NullDistribution))) return(rep(NA_real_, length(observedMPD))) # fixes #196 (all null communities have a single species)
  CummulativeDensityFunction <- ecdf(NullDistribution) # create cumulative density function from null matrix
  
  
  pValues <- CummulativeDensityFunction(observedMPD) # use  cumulative density function on "real" mpd
  
  return(pValues)
}

