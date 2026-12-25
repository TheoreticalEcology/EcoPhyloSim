#' @title Reconstruct a Phylogeny from the Neutral Traits
#' @description Reconstructs a phylogeny of the species of a simulation result by hierarchical clustering (\code{\link[stats]{hclust}}) of their mean neutral traits, e.g. to compare it with the true phylogeny of the simulation. It needs neutral traits (not available from \code{\link{NeutralMod}}) and at least two species.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param ... Optionally the agglomeration method of \code{\link[stats]{hclust}}, given without name after \code{which.result}, e.g. \code{phyloReconstruct(simu, NULL, "average")}; by default "complete".
#' @return An object of class "phylo" with tips named "s" followed by the species ID, as in the phylogeny of the simulation.
#' @family phylogeny
#' @example /inst/examples/reconstructPhylogeny-help.R
#' @export
#' 
phyloReconstruct <- function(simu, which.result = NULL, ...)
{
  which.result <- .whichResult(simu, which.result)
  simu <- simu$Output[[which.result]]
  
  speciesTable <- table(simu$specMat)
  traitMatrix <- simu$neutMat
  if (is.null(traitMatrix) || length(speciesTable) < 2)
    stop("phyloReconstruct() needs neutral traits (not available from NeutralMod()) and at least two species.", call. = FALSE)
  
  meanNeutralTraits <-numeric()  
  for(i in 1:length(speciesTable))
  {
    meanNeutralTraits[i] <- mean(traitMatrix[which(simu$specMat == names(speciesTable)[i])])
  }
  names(meanNeutralTraits) = names(speciesTable)
 
  distNeutral <- data.frame(x = names(speciesTable))
  columnX <- numeric()
  for(i in 1:length(meanNeutralTraits))
  {
    for(j in 1: length(meanNeutralTraits))
    {
      columnX[j] <- abs(meanNeutralTraits[i] - meanNeutralTraits[j] )
    }
    distNeutral <- cbind(distNeutral, columnX)
  }
  distNeutral <- distNeutral[,-1]
  colnames(distNeutral) <- paste("s",names(meanNeutralTraits),  sep = "")
  rownames(distNeutral) <- paste("s",names(meanNeutralTraits),  sep = "")
  
  distMat <- dist(distNeutral, diag = TRUE)

  phyloclust <- ape::as.phylo(stats::hclust(distMat, method = ...))
  return(phyloclust)
}


