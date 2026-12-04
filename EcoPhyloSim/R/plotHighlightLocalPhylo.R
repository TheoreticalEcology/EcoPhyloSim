#' @title Phylogenetic clades
#' @description Visualizes the phylogenetic clades of a local community within a metacommunity. 
#' @param simu Simulation output of the class "EcoPhyloSim", usually consisting of several lists. Needs to contain at least the phylogeny ($phylogeny) and species matrix ($specMat). The species matrix is used as metacommunity
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param plotSize Integer, edge length of the local plots in grid cells (not their area).
#' @param nPlots Integer, number of local communities. For each community a new plot is created.
#' @param subplot if no simu object is given, a community table of a local community can be given here
#' @param phylogeny if no simu object is given, an object of the class 'phylo' can be given here to describe the community's phylogeny
#' @param title string, the title of each plot; by default (NULL), the size and number of the local community.
#' @param size,n Deprecated names of \code{plotSize} and \code{nPlots}.
#' @details This function works with a single simu object (class "EcoPhyloSim"). If no simu object is given, it is also possible to calculate the clades from a given phylogeny and local plots. Here the phylogeny represents the metacommunity within which the local plots create the clades
#' @return None; the function is called for its plots.
#' @example /inst/examples/plotHighlightLocalPhylo-help.R
#' @export
highlightLocalPhylo <- function(simu,which.result=NULL, plotSize, nPlots, subplot = NULL, phylogeny=NULL, title = NULL, size, n){
  size <- renamedArg(plotSize, size, missing(plotSize), missing(size), "plotSize", "size")
  n <- renamedArg(nPlots, n, missing(nPlots), missing(n), "nPlots", "n")
  
  
  if(is.null(subplot)){
  lp <- localPlots(simu = simu, plotSize = size, nPlots = n, community = T, which.result = which.result)
  community <- lp$communityTable} else community <- subplot
  
  if(is.null(phylogeny)){
    if (is.null(which.result)) which.result = length(simu$Output) 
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



