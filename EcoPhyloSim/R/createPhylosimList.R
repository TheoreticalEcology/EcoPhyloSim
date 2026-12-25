#' @title Combine Simulations into an EcoPhyloSimList
#' @description Creates an object of class \code{\link{EcoPhyloSimList}}, the class returned by \code{\link{runSimulationBatch}}, from a list of simulations of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}. \code{createPhylosimList()} is deprecated; use \code{createEcoPhyloSimList()}.
#' @param simu List of at least two objects of class "EcoPhyloSim", e.g. created by \code{\link{runSimulation}}; failed simulations of \code{runSimulationBatch(onError = "NA")} are also accepted.
#' @return An object of class \code{\link{EcoPhyloSimList}}.
#' @details The function makes the methods for "EcoPhyloSimList" objects, e.g. \code{print()} and \code{summary()}, available for simulations that were run separately.
#' @family simulation
#' @example /inst/examples/createPhylosimList-help.R
#' @export
createEcoPhyloSimList<-function(simu){
  simuBatch<-simu
  ok <- function(s) (is.list(s) && !is.null(s$Output)) || !is.null(attr(s, "error")) # simulation, or a failed one
  if (!is.list(simu) || ok(simu) || length(simu) < 2 || !all(vapply(simu, ok, logical(1))))
    stop("simu must be a list of at least two simulations of class EcoPhyloSim.", call. = FALSE)
  class(simuBatch)<-c("EcoPhyloSimList", "PhylosimList")
  return(simuBatch)
}


#' @rdname createEcoPhyloSimList
#' @export
createPhylosimList <- function(simu){
  if (.firstWarning("createPhylosimList")) .Deprecated("createEcoPhyloSimList", old = "createPhylosimList")
  createEcoPhyloSimList(simu)
}
