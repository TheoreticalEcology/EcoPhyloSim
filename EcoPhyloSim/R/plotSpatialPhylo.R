#' @title Plot the Phylogeny, Traits and Spatial Distribution of Species
#' @description Plots the phylogeny of the extant species, their mean traits and their spatial distribution in the grid. \code{plot(simu)} for a simulation \code{simu} is the same as \code{plotSpatialPhylo(simu)}; further arguments of \code{plot()} are passed to \code{plotSpatialPhylo()}.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}. It needs the species matrix (\code{specMat}) and the phylogeny (\code{phylogeny}), and with \code{plotTraits = TRUE} also the trait and environment matrices.
#' @param type What to plot: "spatial" the spatial distribution, "phylogeny" the phylogeny, "both" (default) both of them side by side.
#' @param plotTraits Logical, whether to plot the mean environment and the mean traits of each species in an extra panel (see \code{\link{getAverageTraits}}), as points whose size is proportional to the value.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @details The tip labels of the phylogeny are colored like the species in the spatial distribution; closely related species get similar colors.
#' @return No useful value; the functions are called for the plot.
#' @family plots
#' @order 1
#' @example /inst/examples/plotSpatialPhylo-help.R
#' @import ape
#' 
#' @export
plotSpatialPhylo <- function (simu, type = "both", plotTraits = TRUE, which.result = NULL){
  # the old name plot of type matches plotTraits partially (#212)
  if (is.character(plotTraits)) stop("plotTraits must be TRUE or FALSE; what to plot is given in 'type', not in 'plot'.", call. = FALSE)
  
  which.result <- .whichResult(simu, which.result)
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE) # restores the user's settings also after an error
  
  simu <- simu$Output[[which.result]]
  
  phylogeny = simu$phylogeny
  
  extantPhylogeny <- .dropFossil(phylogeny)
  
  nSpecies = length(extantPhylogeny$tip.label)
  tipCex <- min(1.3, 40 / nSpecies) # smaller tip labels for many species, so that they do not overlap
  
  landscape = simu$specMat
  
  if (plotTraits == TRUE){
    traits = as.matrix(getAverageTraits(simu)[c("env", "envTrait", "compTrait", "neutralTrait")])
    colnames(traits) <- c("environment", "env trait", "comp trait", "neutral trait")  
  }
  
  cols <- speciesColors(extantPhylogeny)
  
  tipNumbers <- as.numeric(sapply(list(extantPhylogeny$tip.label), substring, 2))
  
  landscape <- matrix(as.numeric(factor(landscape, levels = tipNumbers, labels = 1:nSpecies)), nrow = nrow(landscape))
  
  if(type!="both"){
    at <- 0.5
    if(plotTraits==TRUE){
      layout(mat = matrix(1:4, nrow = 2, byrow = TRUE), widths = c(0.5,1), heights = c(0.15,0.8))
      par(mar = c(0,0,0,0), oma = c(2,2,2,2))
      graphics::plot(NULL,frame = FALSE, yaxt='n', xaxt='n', ann=FALSE, xlim = c(0,7), ylim = c(0,3))
      text(1:4 - 0.5, 0, colnames(traits), srt = 60, pos = 4, cex = 0.8)
      plot.new()
      size = dev.size()[2]/3
      graphics::plot(rep(1:4, each = nSpecies), rep(1:nSpecies, 4), cex = size*traits, pch = 16, frame = FALSE, yaxt='n', xaxt='n', ann=FALSE, xlim = c(0,7))
      mtext("Traits", at=0.1, outer=TRUE, cex=1.5)
      at <- 0.6
      
    }
    
    if(plotTraits==FALSE){
      par(mfrow=c(1,1),mar = c(1,1,1,1), oma = c(0,0,2,0))
    }
    if(type=="spatial"){
      .imageGrid(landscape, col = cols, yaxt='n', xaxt='n', bty="n")
      mtext(outer =TRUE ,"Spatial distribution", cex=1.2, at =at)
      
    }
    else{
      if(type=="phylogeny"){
        graphics::plot(extantPhylogeny, tip.color = cols, cex = tipCex)
        mtext(outer =TRUE ,"Phylogeny", cex=1.2, at = at)
        
        
      }
      else stop("type must be \"both\", \"spatial\" or \"phylogeny\".")
    }
  }
  else{
    if(plotTraits==TRUE){
      layout(mat = matrix(1:6, nrow = 2, byrow = TRUE), widths = c(1,0.5,1), heights = c(0.15,0.8))
      par(mar = c(0,0,0,0), oma = c(2,2,2,2))
      plot.new()
      graphics::plot(NULL,frame = FALSE, yaxt='n', xaxt='n', ann=FALSE, xlim = c(0,7), ylim = c(0,3))
      text(1:4 - 0.5, 0, colnames(traits), srt = 60, pos = 4, cex = 0.8)
      plot.new()
      graphics::plot(extantPhylogeny, tip.color = cols, cex = tipCex)
      size = dev.size()[2]/3
      graphics::plot(rep(1:4, each = nSpecies), rep(1:nSpecies, 4), cex = size*traits, pch = 16, frame = FALSE, yaxt='n', xaxt='n', ann=FALSE, xlim = c(0,7))
      par(mar = c(1,1,1,1))
      .imageGrid(landscape, col = cols, yaxt='n', xaxt='n', bty="n")
      mtext("Traits", at=0.48, outer=TRUE, cex=1.2)
      mtext(outer =TRUE ,"Spatial distribution",at =0.8, cex=1.2)
      mtext(outer =TRUE ,"Phylogeny",at =0.2, cex=1.2)
    }
    else{
      par(mfrow=c(1,2), oma = c(0,0,2,0))
      graphics::plot(extantPhylogeny, tip.color = cols, cex = tipCex)
      .imageGrid(landscape, col = cols, yaxt='n', xaxt='n', bty="n")
      mtext(outer =TRUE ,"Spatial distribution",at =0.75, cex=1.2)
      mtext(outer =TRUE ,"Phylogeny",at =0.25, cex=1.2)
    }
  }
}

# Colors of the species in a phylogeny, named by tip label. Colors follow the
# order in which ape plots the tips, so that related species get similar
# colors. The viridis palette is colorblind-safe; its lightest colors are not
# used, as they are hard to read as tip labels.
speciesColors <- function(phylo, alpha = 1) {
  phylo <- ape::reorder.phylo(phylo, "cladewise") # edge order = plotting order of the tips
  n <- length(phylo$tip.label)
  palette <- hcl.colors(n + ceiling(n / 8), "viridis", alpha = alpha)[seq_len(n)]
  cols <- character(n)
  cols[phylo$edge[phylo$edge[, 2] <= n, 2]] <- palette
  setNames(cols, phylo$tip.label)
}

# Draws a grid matrix (rows = y, columns = x) with x horizontally and the
# aspect ratio of the grid; image(m) would put the rows on the x-axis and
# stretch every grid to a square (#211).
.imageGrid <- function(m, asp = 1, xlab = "", ylab = "", ...) {
  image(x = seq_len(ncol(m)), y = seq_len(nrow(m)), z = t(m), asp = asp, xlab = xlab, ylab = ylab, ...)
}
