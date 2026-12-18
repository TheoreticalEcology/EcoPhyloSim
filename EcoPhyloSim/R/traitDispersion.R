#' @title Trait Dispersion within Local Plots
#' @description Tests whether the individuals in random local plots have more similar (trait clustering) or more different traits (trait overdispersion) than individuals drawn at random from the whole grid, for each of the three traits.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; the species matrix (for the grid and the plots) and the trait matrices are used
#' @param which.result the results to use: \code{NULL} (default) for the last, indices of results, or \code{"all"}
#' @param plotSize edge length of the square plots in grid cells, at least 2
#' @param nPlots number of plots per result, placed at random as in \code{\link{localPlots}} (they can overlap)
#' @param nRep number of null communities (at least 2) to which the plots are compared
#' @details For each of \code{nPlots} plots of \code{plotSize} x \code{plotSize} cells, placed at random as in \code{\link{localPlots}}, \code{value} is the standard deviation of the trait of the individuals in the plot. It is compared with \code{nRep} null communities of \code{plotSize^2} individuals drawn at random without replacement from the whole grid, the same for all plots and traits of a result, which give \code{nullMean} and \code{nullSd}. The standardized effect size is \code{ses = (value - nullMean) / nullSd}, and \code{p} is the rank of \code{value} among the values of the null communities, \eqn{p = (1 + \#\{null \le value\}) / (1 + n)}{p = (1 + #(null <= value)) / (1 + n)} for \eqn{n} null communities, as in \code{\link{phylogeneticDispersion}}. Small values of \code{p} (negative \code{ses}) mean that the traits in a plot are more similar than expected (clustering, e.g. from environmental filtering along a spatially structured environment), values near 1 (positive \code{ses}) that they are more different (overdispersion, e.g. from competition between similar individuals).
#'
#' The null communities ignore space. With local dispersal, offspring settle near their parents and inherit their traits, so that traits are clustered within plots also without selection. The neutral trait, which has no effect on the model, shows this baseline: compare the environmental and the competition trait with the neutral trait of the same simulation rather than with \code{p = 0.5}. This holds only if the three traits have the same \code{traitSpeciationJump}, \code{traitEvolution} and \code{traitPull} (also during \code{burnIn}), as by default; otherwise they are clustered to a different degree also without selection.
#'
#' The traits are those of the individuals, so \code{value} includes the variation within species. \code{value}, \code{nullMean}, \code{nullSd}, \code{ses} and \code{p} are \code{NA} for results without traits (e.g. from \code{\link{NeutralMod}}); \code{ses} and \code{p} are also \code{NA} if all null communities have the same value, e.g. for a trait that is the same in all individuals. Plots and null communities are drawn with R's random number generator; use \code{set.seed()} for reproducible results.
#' @return A data frame with one row per trait and plot of each selected result, and the columns \code{result} (name of the result in \code{simu$Output}), \code{generation}, \code{plotSize}, \code{trait} (\code{envTrait}, \code{compTrait}, \code{neutralTrait}), the number of the plot (\code{plot}), the position of its center (\code{x}, \code{y}, as in \code{\link{localPlots}}), \code{value}, \code{nullMean}, \code{nullSd}, \code{ses} and \code{p}.
#' @seealso \code{\link{traitSignal}} for the phylogenetic signal of the traits, \code{\link{phylogeneticDispersion}} for the phylogenetic dispersion of local plots
#' @family species and traits
#' @example inst/examples/traitDispersion-help.R
#' @export
traitDispersion <- function(simu, which.result = NULL, plotSize = 10, nPlots = 20, nRep = 100) {
  .assertSimu(simu)
  results <- .whichResults(simu, which.result)
  checkmate::assert_int(plotSize, lower = 2, upper = min(dim(simu$Output[[results[1]]]$specMat)))
  checkmate::assert_count(nPlots, positive = TRUE)
  checkmate::assert_int(nRep, lower = 2)
  .perResult(simu, results, function(result) cbind(plotSize = plotSize, .traitDispersion(result, plotSize, nPlots, nRep)))
}

# trait dispersion of one result: one row per trait and plot
.traitDispersion <- function(result, plotSize, nPlots, nRep) {
  traits <- c(envTrait = "traitMat", compTrait = "compMat", neutralTrait = "neutMat")
  # the plots of localPlots() as cell indices, so that the same cells can be taken from each trait matrix
  cells <- matrix(seq_along(result$specMat), nrow(result$specMat))
  lp <- localPlots(list(Output = list(list(specMat = cells, envMat = cells, compMat = cells))),
                   plotSize = plotSize, nPlots = nPlots)
  pos <- do.call(rbind, lp$positions)
  null <- replicate(nRep, sample.int(length(cells), plotSize^2)) # cells of the null communities, one per column
  do.call(rbind, lapply(names(traits), function(trait) {
    m <- result[[traits[[trait]]]]
    value <- nullMean <- nullSd <- ses <- p <- rep(NA_real_, nPlots)
    if (!is.null(m)) {
      value <- vapply(lp$subPlots, function(cellsOfPlot) stats::sd(m[c(cellsOfPlot)]), numeric(1))
      nullValues <- apply(null, 2, function(i) stats::sd(m[i]))
      nullMean <- rep(mean(nullValues), nPlots)
      nullSd <- rep(stats::sd(nullValues), nPlots)
      # all null communities equal (e.g. a constant trait or a plot of the whole grid): no test
      if (!.sameValues(nullValues)) {
        ses <- (value - nullMean) / nullSd
        p <- .rankP(value, nullValues)
      } else if (!anyNA(nullValues)) {
        nullSd[] <- 0 # the same on all platforms
      }
    }
    data.frame(trait = trait, plot = seq_len(nPlots), x = pos[, 1], y = pos[, 2], value = value,
               nullMean = nullMean, nullSd = nullSd, ses = ses, p = p)
  }))
}

# whether all values are equal up to rounding (the same individuals in another order can give slightly
# different standard deviations on some platforms, e.g. macOS); TRUE also with NA
.sameValues <- function(x) !isTRUE(diff(range(x)) > sqrt(.Machine$double.eps) * max(abs(x)))
