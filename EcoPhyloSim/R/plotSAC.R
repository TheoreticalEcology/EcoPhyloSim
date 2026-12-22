
#' @title Species Area Curve
#' @description Plots the species area curve of a simulation result, the mean number of species in square subplots as a function of their area, and returns its values.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; only the species matrices (\code{specMat}) are used.
#' @param which.result Integer or integer vector, determines which results should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used. With several results, e.g. \code{c(18, 19, 20)}, or "all", these results are shown in one plot (see 'Details').
#' @param plotSize Integer or integer vector, edge length(s) of the subplots in grid cells (not their area). If not provided, up to 10 logarithmically spaced plot sizes between 2 and the shorter side of the grid will be used.
#' @param nPlots Integer, number of random subplots per size from which the mean species richness is calculated.
#' @param plot Logical determining whether to plot the SAC or not
#' @param title String, determining the title of the plot
#' @param nested Logical, determining whether nested subplots should be used (see \code{\link{localPlots}}).
#' @param size,rep Deprecated names of \code{plotSize} and \code{nPlots}.
#' @details The subplots are drawn at random positions with \code{\link{localPlots}}, so the curve depends on R's random number generator; use \code{set.seed()} for reproducible results. Spatial clustering of species, e.g. with local dispersal, lowers the number of species in small subplots compared with randomly distributed species (see Examples). \cr\cr If which.result = "all" or contains several results, these results are shown in one plot. The colors of the lines are plotted as a gradient from blue (first results) to red (end result).
#' @return A data frame with the columns \code{result} (the name of the result in \code{simu$Output}, e.g. "gen1000"), \code{generation}, \code{size} (the plot area, plotSize^2), \code{sr.Mean} (the mean species richness) and \code{sr.UpperCI}, \code{sr.LowerCI} (its 95% and 5% quantiles); with several results, the rows of all results. Returned invisibly if \code{plot = TRUE}. In version 0.3.3, \code{result} was missing and \code{generation} was only added for several results.
#' @seealso \code{\link{rac}} for the rank abundance curve.
#' @family plots
#' @example /inst/examples/plotSAC-help.R
#' @export
## Modification of the SAC function to plot all recorded time steps
sac <- function(simu, which.result = NULL, plotSize = NULL, nPlots = 50, plot = TRUE, title = "SAC", nested = FALSE, size, rep){
  size <- renamedArg(plotSize, size, missing(plotSize), missing(size), "plotSize", "size")
  n <- renamedArg(nPlots, rep, missing(nPlots), missing(rep), "nPlots", "rep")
  
  meanSpeciesRichnessUpperCI <- numeric()
  meanSpeciesRichnessLowerCI <- numeric()
  
  simulations <- .whichResults(simu, which.result)
  
  colfunc <- colorRampPalette(c("blue", "red"))
  cols<-colfunc(length(simulations))
  
  tables <- list()
  for(t in seq_along(simulations)){ # position, so that t == 1 is the first result (several results)
    res <- simulations[t]
    simu_t <- simu$Output[[res]]
    matrix <- simu_t$specMat
    
    landscapeDim = dim(matrix)
    if (is.null(size)){
      size = unique(as.integer(round(exp(seq(log(2), log(min(landscapeDim)), length.out = 10)))))
    }
    
    
     meanSpeciesRichness <- numeric()

      subPlots <- localPlots(plotSize = size, nPlots = n, simu = simu, which.result = res, nested = nested)$subPlots

      speciesRichness <- sapply(subPlots, SR)
      speciesRichnesslist <-list()
      
      f <- base::rep(1:length(size), length(speciesRichness)/length(size)) # base::, as the argument rep may be missing
      
      for(i in 1: length(speciesRichness)){
        if(i <= length(size)){
          speciesRichnesslist[[f[i]]] <- speciesRichness[i]
        }
        else speciesRichnesslist[[f[i]]] <- c(speciesRichnesslist[[f[i]]],speciesRichness[i])
      }
      
      for(i in 1:length(speciesRichnesslist)){
        meanSpeciesRichness[i] <- mean(speciesRichnesslist[[i]])
      
      
      if(t == 1){
        meanSpeciesRichnessUpperCI[i] <- quantile(speciesRichnesslist[[i]], probs = 0.95, na.rm = T)
        meanSpeciesRichnessLowerCI[i] <- quantile(speciesRichnesslist[[i]], probs = 0.05, na.rm = T)
      } else{
        if(meanSpeciesRichnessUpperCI[i]< quantile(speciesRichnesslist[[i]], probs = 0.95, na.rm = T)){
           meanSpeciesRichnessUpperCI[i] <- quantile(speciesRichnesslist[[i]], probs = 0.95, na.rm = T)
        }
        if(meanSpeciesRichnessLowerCI[i] > quantile(speciesRichnesslist[[i]], probs = 0.05, na.rm = T)){
           meanSpeciesRichnessLowerCI[i] <- quantile(speciesRichnesslist[[i]], probs = 0.05, na.rm = T)
        }
      }}
    
    res_t <- data.frame(size = size^2, sr.Mean = meanSpeciesRichness,
                        sr.UpperCI = sapply(speciesRichnesslist, stats::quantile, probs = 0.95, na.rm = TRUE, names = FALSE),
                        sr.LowerCI = sapply(speciesRichnesslist, stats::quantile, probs = 0.05, na.rm = TRUE, names = FALSE))
    tables[[t]] <- res_t
    if(plot == T){
      if(t == 1){
        if(length(simulations)==1){
          plot(size^2, meanSpeciesRichness, log="xy", xlab="Area (n cells)",
               ylab="Number of Species", main=title, col=t, lwd=2, pch=4, type="b")
          
          polygon(x=c(size^2,rev(size^2)), y=c(meanSpeciesRichnessUpperCI,
                  rev(meanSpeciesRichnessLowerCI)), col="#00000030", border=NA)
          
          lines(size^2, (meanSpeciesRichnessUpperCI), col="red", lty=2, lwd=2)
          lines(size^2, (meanSpeciesRichnessLowerCI), col="red", lty=2, lwd=2)
          
        }else  plot(size^2,meanSpeciesRichness,type="l", log="xy", xlab="Area (n cells)", ylab="Number of Species", main=title, col=cols[t])
      } else{
        lines(size^2,meanSpeciesRichness,type="l", col=cols[t])
        
        if(t == length(simulations)){
         
          polygon(x=c(size^2,rev(size^2)), y=c(meanSpeciesRichnessUpperCI,
                  rev(meanSpeciesRichnessLowerCI)), col="#00000030", border=NA)
          
          lines(size^2, (meanSpeciesRichnessUpperCI), col="red", lty=2, lwd=2)
          lines(size^2, (meanSpeciesRichnessLowerCI), col="red", lty=2, lwd=2)
        }
      }
    }
  }
  # columns result and generation first, also for one result (section 2 of #212)
  id <- data.frame(result = .resultNames(simu, simulations), generation = modelGenerations(simu$Model)[simulations])
  out <- .bindRows(tables, id = id)
  if (plot) invisible(out) else out
}


## Internal function called by SAC
SR <- function(matrix){  
  sr <- length(unique(c(matrix)))
  return(speciesRichness = sr)
}

