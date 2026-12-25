## Class functions for class EcoPhyloSim

#' @title Simulation Results: Class EcoPhyloSim
#' @name EcoPhyloSim-class
#' @aliases EcoPhyloSim-class
#' @description An object of class "EcoPhyloSim" is the result of a simulation with \code{\link{runSimulation}} (or \code{\link{NeutralMod}}). It is a list with the elements \code{Model}, the parameters, and \code{Output}, the results at the recorded generations. \code{print()} shows the main settings and the runtime; \code{summary()} adds the number of species and tree statistics of the last result. \code{plot()} is the same as \code{\link{plotSpatialPhylo}}.
#' @details \code{Model} is the list of parameters created by \code{\link{createCompletePar}}, with the runtime of the simulation in seconds (\code{runtime}) and values used internally.
#'
#' \code{Output} has one element per value of \code{generations} in \code{\link{createCompletePar}}, named \code{gen} followed by the generation (e.g. \code{simu$Output$gen1000}); \code{simu$Output[[length(simu$Output)]]} is the last result. Each element is a list with
#' \describe{
#'   \item{specMat}{matrix of the species IDs of the individuals, one per cell, with \code{y} rows and \code{x} columns. The other matrices have the same layout.}
#'   \item{traitMat}{matrix of the environmental traits of the individuals.}
#'   \item{envMat}{matrix of the environment of the cells.}
#'   \item{compMat}{matrix of the competition traits of the individuals.}
#'   \item{neutMat}{matrix of the neutral traits of the individuals.}
#'   \item{birthMat}{matrix of the generations in which the individuals were born, 0 for the individuals from the start of the simulation; used by \code{\link{getMortalityData}}. Missing in simulations from versions up to 0.3.3 and of \code{\link{NeutralMod}}.}
#'   \item{phylogeny}{the phylogeny, an object of class "phylo" (see \code{\link{runSimulation}} for its time scale and the extinct species it contains), or 0 if the community contains only one species.}
#'   \item{phyloTXT}{the phylogeny in Newick format.}
#'   \item{summaries}{for the last result, the summary statistics if \code{calculateSummaries} was set in \code{\link{createCompletePar}} (see \code{\link{calculateSummaryStatistics}}); NA for the other results and without \code{calculateSummaries}.}
#' }
#' Results of \code{\link{NeutralMod}} contain only \code{specMat}.
#'
#' Before version 0.3.3, the class was called "PhyloSim"; old objects keep working with all functions of the package.
#' @param object,x A simulation, an object of class "EcoPhyloSim"; for \code{print.summary.EcoPhyloSim()}, an object returned by \code{summary()}.
#' @param ... further arguments, currently not used.
#' @return \code{print()} returns \code{x} invisibly. \code{summary()} returns an object of class "summary.EcoPhyloSim": a list with the call (\code{call}), the number of species (\code{species}), the Yule-normalized Colless index (\code{colless}, see \code{\link{collessImbalance}}), the gamma statistic (\code{gamma}, see \code{\link[ape]{gammaStat}}), both NA if the last result has no phylogeny (only one species), and the runtime in seconds (\code{runtime}); its \code{print()} method returns it invisibly.
#' @family simulation
#' @example inst/examples/classPhylosim-help.R
#' @order 1
NULL

#' @rdname plotSpatialPhylo
#' @order 2
#' @param x A simulation, an object of class "EcoPhyloSim" (for \code{plot()}).
#' @param ... further arguments of \code{plot()}, passed to \code{plotSpatialPhylo()}.
#' @export
plot.EcoPhyloSim <- function(x, ...){
  plotSpatialPhylo(x, ...)
}

#' @rdname EcoPhyloSim-class
#' @order 3
#' @export
summary.EcoPhyloSim <- function(object, ...){
  last <- object$Output[[length(object$Output)]]
  structure(list(call = .callString(object$Model), species = specRich(object),
                 colless = tryCatch(collessImbalance(object, norm = "yule"), error = function(e) NA), # NA without phylogeny
                 gamma = tryCatch(.gammaStat(last$phylogeny), error = function(e) NA),
                 runtime = object$Model$runtime), class = "summary.EcoPhyloSim")
}

#' @rdname EcoPhyloSim-class
#' @order 4
#' @export
print.summary.EcoPhyloSim <- function(x, ...){
  cat("EcoPhyloSim simulation\n# Call: ", x$call, "\n------------------------------------\n",
      "Number of Species in Metacommunity: ", x$species, "\n",
      "Colless' Imbalance (Yule-normalized): ", x$colless, "\n", sep = "")
  cat("Gamma: ", x$gamma, "\n")
  cat("Time elapsed: ", x$runtime, " seconds\n", sep = "")
  invisible(x)
}

#' @rdname EcoPhyloSim-class
#' @order 2
#' @export
print.EcoPhyloSim <- function(x, ...){
  cat("EcoPhyloSim simulation\n# Call: ", .callString(x$Model), "\n------------------------------------\n",
      "Time elapsed: ", x$Model$runtime, " seconds\n", sep = "")
  invisible(x)
}

# call that would rerun the main settings, for print() and summary()
.callString <- function(model) {
  gens <- modelGenerations(model)
  g <- if (length(gens) == 1) gens else paste0("c(", paste(gens, collapse = ", "), ")")
  num <- function(v) if (identical(v, "global")) "\"global\"" else if (is.character(v)) v else as.numeric(v) # function as text; logical in old simulations
  neutral <- identical(model$type, "NeutralMod")
  paste0(if (neutral) "NeutralMod(" else "runSimulation(createCompletePar(",
         "x = ", model$x, ", y = ", model$y, ", dispersal = ", num(model$dispersal), ", generations = ", g,
         ", negativeDD = ", num(c(model$negativeDD, model$density)[1]), if (!neutral) paste0(", environment = ", num(model$environment)),
         ", specRate = ", model$specRate, if (neutral) ")" else "))")
}

# objects created before version 0.3.3 have only the class PhyloSim (#212)
#' @rawNamespace S3method(plot, PhyloSim, plot.EcoPhyloSim)
#' @rawNamespace S3method(print, PhyloSim, print.EcoPhyloSim)
#' @rawNamespace S3method(summary, PhyloSim, summary.EcoPhyloSim)
NULL

# TRUE for a simulation, also one created before version 0.3.3 (class PhyloSim)
.isSimu <- function(x) inherits(x, c("EcoPhyloSim", "PhyloSim"))
