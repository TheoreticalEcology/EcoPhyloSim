#' @title Species Richness
#' @description Calculates the number of species in a result of a simulation.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; only the species matrices (\code{specMat}) are used.
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @return The number of species, an integer.
#' @seealso \code{\link{expectedRichness}} for the expected number of species in a neutral model with global dispersal.
#' @family species and traits
#' @family summary statistics
#' @example inst/examples/speciesRichness-help.R
#' @export

specRich <-function(simu,which.result=NULL){
  
  which.result <- .whichResult(simu, which.result)
  simu <- simu$Output[[which.result]]
  
  matrix <- simu$specMat
  
  sr <- length(unique(c(matrix)))
  return(speciesRichness = sr)
}

