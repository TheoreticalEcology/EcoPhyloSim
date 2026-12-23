#' @title Lists of Simulations: Class EcoPhyloSimList
#' @name EcoPhyloSimList
#' @aliases PhylosimList
#' @description An object of class "EcoPhyloSimList" is a list of simulation results of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, one for each parameter set. It is returned by \code{\link{runSimulationBatch}} (without \code{statistics}, or as element \code{simulations} with \code{keepSimulations = TRUE}) and created from a list of "EcoPhyloSim" objects by \code{\link{createEcoPhyloSimList}}. Its elements are accessed by indexing, e.g. \code{simuList[[2]]}, and can be passed to all functions for "EcoPhyloSim" objects; with \code{onError = "NA"} in \code{\link{runSimulationBatch}}, failed simulations are NA.
#'
#' \code{print()} shows the main parameters, the number of species and the last recorded generation of each simulation; \code{summary()} adds the Yule-normalized Colless index and the gamma statistic. \code{plot()} plots each simulation with \code{\link{plotSpatialPhylo}}, one after the other; in interactive sessions, the next plot is shown after a key is pressed (see \code{\link[grDevices]{devAskNewPage}}).
#' @details Before version 0.3.3, the class was called "PhylosimList"; new objects also carry this class until version 0.4, and old objects keep working.
#' @param x,object A list of simulations, an object of class "EcoPhyloSimList"; for \code{print.summary.EcoPhyloSimList()}, an object returned by \code{summary()}.
#' @param ... for \code{plot()}, further arguments passed to \code{\link{plotSpatialPhylo}}; otherwise currently not used.
#' @return \code{print()} returns \code{x} invisibly, and \code{plot()} returns NULL invisibly. \code{summary()} returns a data frame of class "summary.EcoPhyloSimList" with one row per simulation; its \code{print()} method returns it invisibly.
#' @family simulation
#' @example inst/examples/classPhylosimList-help.R
NULL

#' @rdname EcoPhyloSimList
#' @export
plot.EcoPhyloSimList <- function(x, ...){
  old <- grDevices::devAskNewPage(length(x) > 1 && grDevices::dev.interactive())
  on.exit(grDevices::devAskNewPage(old))
  for (i in seq_along(x)) plotSpatialPhylo(x[[i]], ...)
}

#' @rdname EcoPhyloSimList
#' @export
print.EcoPhyloSimList <- function(x, ...){
  cat("EcoPhyloSimList of", length(x), "simulations\n")
  print(.listTable(x, trees = FALSE), row.names = FALSE)
  invisible(x)
}

#' @rdname EcoPhyloSimList
#' @export
summary.EcoPhyloSimList <- function(object, ...){
  structure(.listTable(object, trees = TRUE), class = c("summary.EcoPhyloSimList", "data.frame"))
}

#' @rdname EcoPhyloSimList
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
