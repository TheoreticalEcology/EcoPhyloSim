## Class functions for class EcoPhyloSim

#' @title Plot objects of class EcoPhyloSim
#' @description Plots the phylogeny tree, the spatial abundance of the evolved species and their traits.
#' @param x Simulation output of \code{\link{runSimulation}}
#' @param ... further arguments, passed to \code{\link{plotSpatialPhylo}}
#' @details The tip labels of the phylogeny tree are colored according to the spatial abundance plot.
#' @export
plot.EcoPhyloSim <- function(x, ...){
  plotSpatialPhylo(x, ...)
}

#' @title Summary for objects of class EcoPhyloSim
#' @description Summarizes the parameter settings, the runtime, the number of species and the tree statistics of the last result.
#' @param object Simulation output of \code{\link{runSimulation}}
#' @param x An object returned by \code{summary()}
#' @param ... further arguments, currently not used
#' @return An object of class "summary.EcoPhyloSim": a list with the call (\code{call}), the number of species (\code{species}), the Yule-normalized Colless index (\code{colless}), the gamma statistic (\code{gamma}) and the runtime in seconds (\code{runtime}); \code{print()} returns it invisibly.
#' @export
summary.EcoPhyloSim <- function(object, ...){
  last <- object$Output[[length(object$Output)]]
  structure(list(call = .callString(object$Model), species = specRich(object),
                 colless = tryCatch(collessImbalance(object, norm = "yule"), error = function(e) NA), # NA without phylogeny
                 gamma = tryCatch(.gammaStat(last$phylogeny), error = function(e) NA),
                 runtime = object$Model$runtime), class = "summary.EcoPhyloSim")
}

#' @rdname summary.EcoPhyloSim
#' @export
print.summary.EcoPhyloSim <- function(x, ...){
  cat("EcoPhyloSim simulation\n# Call: ", x$call, "\n------------------------------------\n",
      "Number of Species in Metacommunity: ", x$species, "\n",
      "Colless' Imbalance (Yule-normalized): ", x$colless, "\n", sep = "")
  cat("Gamma: ", x$gamma, "\n")
  cat("Time elapsed: ", x$runtime, " seconds\n", sep = "")
  invisible(x)
}

#' @title Print objects of class EcoPhyloSim
#' @description Prints the parameter settings and the runtime.
#' @param x Simulation output of \code{\link{runSimulation}}
#' @param ... further arguments, currently not used
#' @return \code{x}, invisibly.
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
  paste0("runSimulation(x = ", model$x, ", y = ", model$y, ", dispersal = '", model$dispersal, "', generations = ", g,
         ", negativeDD = ", c(model$negativeDD, model$density)[1], ", environment = ", model$environment,
         ", specRate = ", model$specRate, ")")
}

# objects created before version 0.3.3 have only the class PhyloSim (#212)
#' @rawNamespace S3method(plot, PhyloSim, plot.EcoPhyloSim)
#' @rawNamespace S3method(print, PhyloSim, print.EcoPhyloSim)
#' @rawNamespace S3method(summary, PhyloSim, summary.EcoPhyloSim)
NULL

# TRUE for a simulation, also one created before version 0.3.3 (class PhyloSim)
.isSimu <- function(x) inherits(x, c("EcoPhyloSim", "PhyloSim"))
