#' @title Class EcoPhyloSimList
#' @name EcoPhyloSimList
#' @aliases PhylosimList
#' @description An object of class "EcoPhyloSimList" is a list of simulation outputs of class "EcoPhyloSim" (see \code{\link{runSimulation}}), one for each parameter set. It is returned by \code{\link{runSimulationBatch}} and created from a list of "EcoPhyloSim" objects by \code{\link{createEcoPhyloSimList}}. Before version 0.3.3, the class was called "PhylosimList"; new objects also carry this class until version 0.4, and old objects keep working. Its elements are accessed by indexing, e.g. \code{simuList[[2]]}, and can be passed to all functions for "EcoPhyloSim" objects; with \code{onError = "NA"} in \code{\link{runSimulationBatch}}, failed simulations are NA.
#' @details Methods for "EcoPhyloSimList" objects: \code{\link[=plot.EcoPhyloSimList]{plot}}, \code{\link[=print.EcoPhyloSimList]{print}} and \code{\link[=summary.EcoPhyloSimList]{summary}}.
NULL

#' @title Plot all objects in an object of class EcoPhyloSimList
#' @description Plots the phylogeny tree, the spatial abundance of the evolved species and their traits of each simulation, one after the other.
#' @param x Simulation output of \code{\link{runSimulationBatch}}
#' @param ... further arguments, passed to \code{\link{plotSpatialPhylo}}
#' @details In interactive sessions, the next plot is shown after a key is pressed (see \code{\link[grDevices]{devAskNewPage}}).
#' @export
plot.EcoPhyloSimList <- function(x, ...){
  old <- grDevices::devAskNewPage(length(x) > 1 && grDevices::dev.interactive())
  on.exit(grDevices::devAskNewPage(old))
  for (i in seq_along(x)) plotSpatialPhylo(x[[i]], ...)
}

#' @title Print objects of class EcoPhyloSimList
#' @description Prints the parameter settings, species richness and number of generations of each simulation.
#' @param x Simulation output of \code{\link{runSimulationBatch}}
#' @param ... further arguments, currently not used
#' @return \code{x}, invisibly.
#' @export
print.EcoPhyloSimList <- function(x, ...){
  cat("EcoPhyloSimList of", length(x), "simulations\n")
  print(.listTable(x, trees = FALSE), row.names = FALSE)
  invisible(x)
}

#' @title Summary for objects of class EcoPhyloSimList
#' @description Summarizes the parameter settings, species richness, the Yule-normalized Colless index and Gamma of each simulation.
#' @param object Simulation output of \code{\link{runSimulationBatch}}
#' @param x An object returned by \code{summary()}
#' @param ... further arguments, currently not used
#' @return A data frame of class "summary.EcoPhyloSimList" with one row per simulation; \code{print()} returns it invisibly.
#' @export
summary.EcoPhyloSimList <- function(object, ...){
  structure(.listTable(object, trees = TRUE), class = c("summary.EcoPhyloSimList", "data.frame"))
}

#' @rdname summary.EcoPhyloSimList
#' @export
print.summary.EcoPhyloSimList <- function(x, ...){
  cat("Summary of an EcoPhyloSimList of", nrow(x), "simulations\n")
  print(structure(x, class = "data.frame"), row.names = FALSE)
  invisible(x)
}

# one row per simulation of a list, for print() and summary()
.listTable <- function(x, trees) {
  rows <- lapply(seq_along(x), function(i) {
    if (!.isSimu(x[[i]])) return(NULL) # failed simulation (onError = "NA"): a row of NA
    m <- x[[i]]$Model
    r <- data.frame(simu = i, x = m$x, y = m$y, dispersal = as.character(m$dispersal),
                    negativeDD = as.numeric(c(m$negativeDD, m$density)[1]), environment = as.numeric(m$environment),
                    species = specRich(x[[i]]), generations = utils::tail(modelGenerations(m), 1))
    if (trees) {
      s <- summary.EcoPhyloSim(x[[i]])
      r$colless <- round(s$colless, 3)
      r$gamma <- round(s$gamma, 3)
    }
    r
  })
  out <- .bindRows(rows)
  if (is.null(out)) return(data.frame(simu = seq_along(x)))
  out$simu <- seq_along(x)
  out
}

# objects created before version 0.3.3 have class PhylosimList (#92)
#' @rawNamespace S3method(plot, PhylosimList, plot.EcoPhyloSimList)
#' @rawNamespace S3method(print, PhylosimList, print.EcoPhyloSimList)
#' @rawNamespace S3method(summary, PhylosimList, summary.EcoPhyloSimList)
NULL
