#' @title Phylogenetic Dispersion of Several Simulations
#' @description Compares the phylogenetic dispersion of random local plots with null models (see \code{\link{nullModel}}) for one simulation or a list of simulations, e.g. from \code{\link{runSimulationBatch}}, and for several plot sizes.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, or a list of them, e.g. an \code{\link{EcoPhyloSimList}}.
#' @param plotlengths Integer or vector of integers, edge length(s) of the sample plots used in the null models.
#' @param plots Integer, number of sample plots per simulation and plot size.
#' @param replicates Integer, number of null communities (or randomizations for "PhylPool" and "SamplePool").
#' @param type String, determines which null model should be created. Possible inputs are "PhylMeta" (default), "PhylSample", "PhylPool", "SamplePool" (see details).
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used. You can choose one or several results (e.g. which.result = c(1, 2)), or use all results with which.result = "all".
#' @param reduce Logical, currently not used by this function (reserved for a future implementation; has no effect on the output).
#' @param fun String, currently not used by this function; MPD is always used.
#' @details In the type argument "PhylMeta" is equivalent to \code{\link{nullModel}} with abundance = FALSE, "PhylSample" is equivalent to the same function with abundance = TRUE, whereas the two other options use \code{\link[picante]{ses.mpd}}. "PhylPool" uses the argument null.model = "phylogeny.pool", "SamplePool" is setting null.model to "sample.pool". \cr\cr For more information see \code{\link{nullModel}}. \cr\cr The output has length max(which.result), by default the number of recorded results; elements of results not requested are NULL.
#' @return A nested list of p-values: \code{output[[t]][[n]]} is, for result \code{t} and simulation \code{n}, a list named by plot size with a vector of one p-value per sample plot for each size in \code{plotlengths}; plots with a single species get NA. For a single simulation, \code{n} is 1. The results of several simulations can be plotted with \code{\link{plotPhylogeneticDispersion}}.
#' @seealso \code{\link{nullModel}} for one simulation and plot size.
#' @family phylogeny
#' @example /inst/examples/phylogeneticDispersion-help.R
#'
#' @export

# Version that accepts multiple types
calculatePhylogeneticDispersion <- function(simu, plotlengths = 10,  plots = 200, replicates = 500, type = "PhylMeta",  which.result = NULL, reduce= FALSE, fun="mpd"){
  
  if (.isSimu(simu)) simu = list(simu)
  
  ## TODO implement function for only 1 scenario
  
  nScenarios = length(simu) 
  nRuns = length(simu[[1]]$Output)
  parIndex = simu[[1]] 
  times <- which.result
  if(is.null(times)){
    times = nRuns
  }
  
  if(is.null(times) == FALSE){
    if(identical(times, "all")){
      times = c(1:nRuns)     
    }
  }
  # type / scenario / plotlength / repetition
  
  pValues = list()
  
  
  
  for(i in times){
    pValues[[i]] = list()
    timeindex = i
    
    for(k in 1:nScenarios){
      pValues[[i]][[k]] = list()
      
      
      phyl <- simu[[k]]$Output[[timeindex]]$phylogeny
      if (type %in% c("PhylPool", "SamplePool")) extantPhyloDis <- .cophenetic(.dropFossil(phyl)) # PhylMeta and PhylSample compute it in nullModel()
      
      pval = list()
      for (j in 1:length(plotlengths)){
        
        plotsize = plotlengths[j]
        
        
        
        if (type == "PhylMeta"){
          pval[[j]] <- nullModel(simu[[k]], localPlotSize = plotsize, numberOfPlots = plots,
                                 which.result = timeindex, repetitions = replicates,
                                 fun = "mpd")
        
          }else if (type == "PhylSample"){
          pval[[j]] <- nullModel(simu[[k]], localPlotSize = plotsize, abundance = TRUE,
                                 numberOfPlots = plots, which.result = timeindex, 
                                 repetitions = replicates)    
        
          }else if (type == "PhylPool"){
          comMat <- localPlots(simu[[k]], plotSize = plotsize, nPlots = plots, 
                               which.result = timeindex, community = T)$communityTable
          
          pval[[j]] <- picante::ses.mpd(samp = comMat, dis = extantPhyloDis, 
                                        null.model = "phylogeny.pool", abundance.weighted = TRUE,
                                        runs = replicates)$mpd.obs.p      
        
          }else if (type == "SamplePool"){
          comMat <- localPlots(simu[[k]], plotSize = plotsize, nPlots = plots, 
                               which.result = timeindex, community = T)$communityTable
         
          pval[[j]] <- picante::ses.mpd(samp = comMat, dis = extantPhyloDis, 
                                        null.model = "sample.pool", abundance.weighted = TRUE, 
                                        runs = replicates)$mpd.obs.p
        }
        
      }
      names(pval)<-plotlengths
      
      pValues[[i]][[k]] <- pval
   
    }
    
  }
  
  return(pValues)
}




