#' @title Plot the Trait Distributions of Species
#' @description Plots histograms of the environmental, competition and neutral traits of the individuals of each species, and optionally the relation of the traits to the environment and their spatial distribution.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}. It needs the species matrix, the three trait matrices (\code{traitMat}, \code{compMat}, \code{neutMat}), the environment matrix (\code{envMat}) and, for more than one species, the phylogeny.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param type "hist" (default) for the histograms only, or "all" for the traits of the individuals plotted against the environment of their cells, the spatial distribution of the traits (gray scale) and the histograms.
#' @details The histograms, one per species with the same bins for all species, show log(1 + frequency), so that bins with a single individual are visible, and are colored as in \code{\link{plotSpatialPhylo}}; a community of a single species, which has no phylogeny, is drawn in gray.
#' @return No useful value; the function is called for the plot.
#' @seealso \code{\link{getAverageTraits}} and \code{\link{getSpeciesTraits}} for the trait values.
#' @family plots
#' @example /inst/examples/plotTraitDistribution-help.R
#' @export

plotTraitDistribution <- function (simu, type = "hist", which.result = NULL){
  
  which.result <- .whichResult(simu, which.result)
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE) # restores the user's settings also after an error
  
  dat <- simu$Output[[which.result]]
  
  names <- unique(as.numeric(dat$specMat))
  # same species colors as in plotSpatialPhylo(), without random numbers (#156)
  # a single species has no phylogeny and is drawn in gray
  cols <- if (length(names) > 1) unname(speciesColors(.dropFossil(dat$phylogeny), alpha = 0.5)[paste0("s", names)]) else NA
  cols[is.na(cols)] <- grey(0.5, alpha = 0.5)
  ymax <- max(1, log1p(max(table(dat$specMat)))) # no histogram bin can exceed the largest abundance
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
    
    .imageGrid(dat$traitMat, xaxt="n", yaxt="n", ylab="Spatial Distribution",useRaster =TRUE,col = grey(seq(0, 1, length = 256)), bty="n")
    .imageGrid(dat$compMat, xaxt="n", yaxt="n",useRaster =TRUE,col = grey(seq(0, 1, length = 256)), bty="n")
    .imageGrid(dat$neutMat, xaxt="n", yaxt="n",useRaster =TRUE,col = grey(seq(0, 1, length = 256)), bty="n")
    
    }else{par(mfrow=c(1,3))}
   
  mats <- list("Environment Histogram" = dat$traitMat, "Competition Histogram" = dat$compMat,
               "Neutral Histogram" = dat$neutMat)
  for (main in names(mats)) {
    traits <- mats[[main]]
    breaks <- pretty(range(traits), 50) # the same for all species; else a single individual gives a very wide bar
    for (i in seq_along(names)) {
      f <- hist(traits[dat$specMat == names[i]], breaks = breaks, plot = FALSE)
      f$counts <- log1p(f$counts)
      f$equidist <- TRUE # else plot() shows densities if rounding makes narrow bins unequal
      if (i == 1) plot(f, ylim = c(0, ymax), xlim = range(traits), col = cols[i], ylab = "log(1 + Frequency)",
                       xlab = "Value", main = main, border = 0)
      else plot(f, add = TRUE, col = cols[i], border = 0)
    }
  }
}


