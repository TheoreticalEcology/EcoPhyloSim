#' @title EcoPhyloSimList creator
#' @description Creates an object of class "EcoPhyloSimList" from a list of "EcoPhyloSim" objects.
#' @param simu List of objects of class "EcoPhyloSim" as created by \code{\link{runSimulation}}
#' @return An object of class \code{\link{EcoPhyloSimList}}
#' @details The function is used to make functions for objects of class "EcoPhyloSimList" usable for objects of class "EcoPhyloSim". The function needs at least two objects to work.
#' @example /inst/examples/createPhylosimList-help.R
#' @export
createEcoPhyloSimList<-function(simu){
  simuBatch<-simu
  if(length(simuBatch) < 2) stop("Invalid argument. List of objects too short.")
  class(simuBatch)<-c("EcoPhyloSimList", "PhylosimList")
  return(simuBatch)
}


#' @rdname createEcoPhyloSimList
#' @details \code{createPhylosimList()} is the deprecated name of \code{createEcoPhyloSimList()}.
#' @export
createPhylosimList <- function(simu){
  if (.firstWarning("createPhylosimList")) .Deprecated("createEcoPhyloSimList", old = "createPhylosimList")
  createEcoPhyloSimList(simu)
}
