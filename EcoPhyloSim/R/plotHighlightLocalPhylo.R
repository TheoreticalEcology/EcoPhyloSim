#' @title Plot Local Communities in the Phylogeny
#' @description Draws random local plots (see \code{\link{localPlots}}) and plots, for each of them, the phylogeny of the whole community (the metacommunity) with the branches leading to the species of the plot in black.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}. It needs the phylogeny (\code{phylogeny}) and the species matrix (\code{specMat}), the metacommunity from which the local plots are drawn.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param plotSize Integer, edge length of the local plots in grid cells (not their area).
#' @param nPlots Integer, number of local communities; one plot is drawn for each.
#' @param subplot If no \code{simu} is given, a community table of the local communities, with plots in rows and species in columns (as \code{communityTable} of \code{\link{localPlots}}).
#' @param phylogeny If no \code{simu} is given, the phylogeny of the metacommunity, an object of class "phylo".
#' @param title string, the title of each plot; by default (NULL), the size and number of the local community.
#' @param size,n Deprecated names of \code{plotSize} and \code{nPlots}.
#' @details Instead of a simulation, a community table (\code{subplot}) and a phylogeny (\code{phylogeny}) can be given.
#' @return None (invisible NULL); the function is called for its plots.
#' @family plots
#' @family phylogeny
#' @example /inst/examples/plotHighlightLocalPhylo-help.R
#' @export
highlightLocalPhylo <- function(simu,which.result=NULL, plotSize, nPlots, subplot = NULL, phylogeny=NULL, title = NULL, size, n){
  size <- renamedArg(plotSize, size, missing(plotSize), missing(size), "plotSize", "size")
  n <- renamedArg(nPlots, n, missing(nPlots), missing(n), "nPlots", "n")
  
  
  if(is.null(subplot)){
  lp <- localPlots(simu = simu, plotSize = size, nPlots = n, community = T, which.result = which.result)
  community <- lp$communityTable} else community <- subplot
  
  if(is.null(phylogeny)){
    which.result <- .whichResult(simu, which.result)
    simu <- simu$Output[[which.result]]
  
  phylo <- simu$phylogeny} else phylo <- phylogeny
  phylo <- .dropFossil(phylo)
  
  for( i in 1:n){
    x <- phylo$tip.label[is.element(phylo$tip.label,names(community[which(community[i,] > 0)]))]
    y <- phylo$tip.label[!is.element(phylo$tip.label,names(community[which(community[i,] > 0)]))]
    xy <- list(x,y)
    
    group <- ape::which.edge(phylo, x)
    
    cladecolor<-rep("darkgrey", dim(phylo$edge)[1])
    cladecolor[group]<-"black"
    
    cladewidth<-rep(1, dim(phylo$edge)[1])
    cladewidth[group]<-2
    
    main <- if (is.null(title)) paste("Local Plots (size =",size,")","Within Metacommunity \n Local Community", i,"/",n) else title
    plot(phylo,  direction="downwards", show.tip.label=F, show.node.label=F, edge.color=cladecolor, edge.width=cladewidth, main = main)
    
    place<- numeric(length(x))
    for(k in 1:length(x)){
      place[k] <- which(phylo$tip.label==x[k])
    }
    
    ape::tiplabels(text = x,tip = place, frame ="none", srt = 270, adj=0, cex = min(1, 40 / length(phylo$tip.label)), xpd = NA)
    ape::add.scale.bar()
  }
}



