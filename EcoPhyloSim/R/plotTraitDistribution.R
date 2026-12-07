#' @title Plot the Trait Distributions of Species
#' @description Plots histograms of the environmental, competition and neutral traits of the individuals of each species, and optionally the relation of the traits to the environment and their spatial distribution.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}. It needs the species matrix, the three trait matrices (\code{traitMat}, \code{compMat}, \code{neutMat}), the environment matrix (\code{envMat}) and the phylogeny.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param type "hist" (default) for the histograms only, or "all" for the traits of the individuals plotted against the environment of their cells, the spatial distribution of the traits (grey scale) and the histograms.
#' @details The histograms show the logarithm of the frequencies, one histogram per species, colored as in \code{\link{plotSpatialPhylo}}.
#' @return No useful value; the function is called for the plot (invisibly, it returns graphical parameters).
#' @seealso \code{\link{getAverageTraits}} and \code{\link{getSpeciesTraits}} for the trait values.
#' @family plots
#' @example /inst/examples/plotTraitDistribution-help.R
#' @export

plotTraitDistribution <- function (simu, type = "hist", which.result = NULL){
  
  oldpar<-par()
  
  which.result <- .whichResult(simu, which.result)
  dat <- simu$Output[[which.result]]
  
  names <- unique(as.numeric(dat$specMat))
  # same species colors as in plotSpatialPhylo(), without random numbers (#156)
  cols <- unname(speciesColors(.dropFossil(dat$phylogeny), alpha = 0.5)[paste0("s", names)])
  cols[is.na(cols)] <- grey(0.5, alpha = 0.5)
  ymax <- max(1, log(max(table(dat$specMat)))) # no histogram bin can exceed the largest abundance
  colmat <- dat$specMat
  for(i in 1:length(names)){
    colmat[colmat==names[i]] <- cols[i]}
  
  if(type == "all"){
    par(mfrow=c(3,3))
    par(mar = c(5, 4, 2, 2))
    
    plot(dat$traitMat~dat$envMat, col = colmat, ylab="Trait", xlab="Environment"  )
    title("Environmental Trait")
    plot(dat$compMat~dat$envMat, col = colmat, ylab= "", xlab="Environment")
    title("Competition Trait")
    plot(dat$neutMat~dat$envMat, col = colmat, ylab= "", xlab="Environment")
    title("Neutral Trait")
    
    .imageGrid(dat$traitMat, xaxt="n", yaxt="n", ylab="Spatial Distribution",useRaster =T,col = grey(seq(0, 1, length = 256)), bty="n")
    .imageGrid(dat$compMat, xaxt="n", yaxt="n",useRaster =T,col = grey(seq(0, 1, length = 256)), bty="n")
    .imageGrid(dat$neutMat, xaxt="n", yaxt="n",useRaster =T,col = grey(seq(0, 1, length = 256)), bty="n")
    
    }else{par(mfrow=c(1,3))}
   
  xmax <- max(dat$traitMat) 
  xmin <- min(dat$traitMat)
  
  f <- hist(dat$traitMat[dat$specMat==names[1]], plot=F)
  f$counts <- log(f$counts)
  plot(f,ylim = c(0, ymax), xlim=c(xmin,xmax), col =cols[1], ylab="log(Frequency)" , xlab="Value", main = "Environment Histogram", border =0)
  
  for(i in 2:length(names)){
    f <- hist(dat$traitMat[dat$specMat==names[i]], plot=F)
    f$counts <- log(f$counts)
    plot(f, add=T, col =cols[i], border =0)
  }
  
  
  xmax <- max(dat$compMat) 
  xmin <- min(dat$compMat)
  
  f <- hist(dat$compMat[dat$specMat==names[1]], plot=F)
  f$counts <- log(f$counts)
  plot(f,ylim = c(0, ymax), xlim=c(xmin,xmax), col =cols[1], ylab="log(Frequency)" , xlab="Value", main = "Competition Histogram", border =0)
  
  for(i in 2:length(names)){
    f <- hist(dat$compMat[dat$specMat==names[i]], plot=F)
    f$counts <- log(f$counts)
    plot(f, add=T, col =cols[i], border =0)
  }
  
  
  xmax <- max(dat$neutMat) 
  xmin <- min(dat$neutMat)
  
  f <- hist(dat$neutMat[dat$specMat==names[1]], plot=F)
  f$counts <- log(f$counts)
  plot(f,ylim = c(0, ymax), xlim=c(xmin,xmax), col =cols[1], ylab="log(Frequency)" , xlab="Value", main = "Neutral Histogram", border =0)
  
  for(i in 2:length(names)){
    f <- hist(dat$neutMat[dat$specMat==names[i]], plot=F)
    f$counts <- log(f$counts)
    plot(f, add=T, col =cols[i], border =0)
    
  }
  par(mfrow=oldpar$mfrow, mar=oldpar$mar)
}


