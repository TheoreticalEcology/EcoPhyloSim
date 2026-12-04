#' @title Get Average Traits
#' @description calculates the arithmetic mean of the trait values for each species. 
#' @param simu Simulation output of the class "EcoPhyloSim", usually consisting of several lists. Needs to contain at least the spatial species matrix ($specMat) the environment matrix ($envMat) and the three different trait matrices ($traitMat,$compMat, $neutMat). With orderPhylo = TRUE, the phylogeny ($phylogeny) is also needed.    
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param orderPhylo Logical, determines whether species in the output are ordered according to the tips of the phylogeny (useful for aligning trait values with a phylogeny plot), rather than in the order returned by the species matrix. Default is TRUE.
#' @return A data frame with one row per species: \code{species}, the mean environment of the cells of the species (\code{env}) and the means of its traits (\code{envTrait}, \code{compTrait}, \code{neutralTrait}); the row names are the species IDs.
#' @export

getAverageTraits <- function(simu,which.result =NULL,orderPhylo = T){
  
  if(.isSimu(simu)){
    if (is.null(which.result)) which.result = length(simu$Output) 
    simu <- simu$Output[[which.result]]}
  
  if(orderPhylo == T){
    extantPhylogeny <- .dropFossil(simu$phylogeny)
    species =  as.numeric(sapply(list(extantPhylogeny$tip.label), substring, 2))    
  }else{
    species = unique(as.vector(simu$specMat))
  }
  
  means <- function(mat) vapply(species, function(sp) mean(mat[simu$specMat == sp]), numeric(1))
  data.frame(species = species, env = means(simu$envMat), envTrait = means(simu$traitMat),
             compTrait = means(simu$compMat), neutralTrait = means(simu$neutMat), row.names = species)
}


