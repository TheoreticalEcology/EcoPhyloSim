#' @title Phylogenetic Dispersion of Local Plots
#' @description Tests whether the species in random local plots of a simulation are more closely (phylogenetic clustering) or more distantly related (overdispersion) than expected, from their mean pairwise phylogenetic distance (MPD). By default, the expectation comes from random communities drawn from the abundances in the whole grid, as commonly done with field data. With \code{null = "neutral"}, it comes from neutral simulations with the same grid, dispersal and speciation rate, so that the clustering that dispersal limitation alone produces is not reported as clustering.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, e.g. from \code{\link{runSimulation}}
#' @param which.result the results to use: \code{NULL} (default) for the last, indices of results, or \code{"all"}
#' @param plotSize edge length of the square plots in grid cells
#' @param nPlots number of plots per result, placed at random (they can overlap); for \code{null = "neutral"}, each neutral simulation contributes \code{max(nPlots, 20)} plots to the reference (step 2 in Details)
#' @param nRep number of null communities per result (at least 2) to which the MPD of the plots is compared (step 1 in Details)
#' @param null the null model: \code{"metacommunity"} (default) or \code{"neutral"} (see Details). With local dispersal, \code{"metacommunity"} also reports the phylogenetic clustering that dispersal limitation alone produces; \code{"neutral"} separates it from the effects of other processes.
#' @param abundanceWeighted logical, whether the MPD is weighted by the abundances of the species (see \code{\link[picante]{mpd}})
#' @param nSim number of neutral simulations for \code{null = "neutral"}, if \code{nullSimu} is not given
#' @param nullSimu optional, neutral simulations for \code{null = "neutral"} (a list of \code{EcoPhyloSim} objects, e.g. from \code{\link{runSimulationBatch}}), with the same grid as \code{simu} and results at the generations of the selected results; useful to reuse them for several simulations or plot sizes
#' @param parallel passed to \code{\link{runSimulationBatch}} for the neutral simulations
#' @details The dispersion is computed in up to two steps:
#'
#' \enumerate{
#'   \item \strong{Comparison with the metacommunity.} \code{nPlots} plots of \code{plotSize} x \code{plotSize} cells are placed at random with \code{\link{localPlots}}, and the MPD of the extant species in each plot is computed with \code{\link[picante]{mpd}}. \code{nRep} null communities of the same number of individuals are drawn from the abundances of the species in the whole grid (a multinomial distribution), and their MPD gives \code{nullMean} and \code{nullSd}. The standardized effect size is \code{sesMetacommunity = (mpd - nullMean) / nullSd}. For \code{null = "metacommunity"}, \code{ses} is \code{sesMetacommunity}, and \code{p} is the rank of \code{mpd} among the MPD of the null communities, \eqn{p = (1 + \#\{null \le mpd\}) / (1 + n)}{p = (1 + #(null <= mpd)) / (1 + n)} for \eqn{n} null communities. This is the null model of \code{\link{nullModel}}.
#'   \item \strong{Calibration with neutral simulations.} The null communities of step 1 ignore space. With local dispersal, offspring settle near their parents and new species arise from single individuals, so related species occur close together also without environmental filtering or competition, and plots look clustered in step 1. For \code{null = "neutral"}, step 1 is also applied to \code{max(nPlots, 20)} plots of each neutral simulation (or each of \code{nullSimu}), at the generation of the result, with the same plot size and number of null communities. \code{sesMetacommunity} of the plots of \code{simu} is then compared with the pooled values of the plots of the neutral simulations: \code{ses} is standardized by their mean and standard deviation, and \code{p} is the rank as in step 1. The values of step 1 are used instead of the MPD because the phylogenies, and thus the scale of the MPD, differ between simulations. The smallest possible \code{p} is \eqn{1 / (1 + m)}{1 / (1 + m)} for \eqn{m}{m} reference plots, e.g. 1/201 with 10 neutral simulations and 20 plots each.
#' }
#'
#' The neutral simulations have the parameters \code{x}, \code{y}, \code{dispersal}, \code{specRate}, \code{protracted}, \code{fission}, \code{prunePhylogeny} and \code{convertToBinaryTree} of \code{simu}, and the defaults of \code{\link{createCompletePar}} otherwise (no environmental filtering, density dependence or red queen). They run up to the last generation of the selected results and take about as long as a neutral run of the same size, so pass them in \code{nullSimu} to reuse them.
#'
#' Small values of \code{p} (and negative values of \code{ses}) mean that the species in a plot are more closely related than expected (phylogenetic clustering), values of \code{p} near 1 (positive \code{ses}) that they are more distantly related (overdispersion). In neutral simulations, \code{p} is about uniformly distributed with \code{null = "neutral"}; with \code{null = "metacommunity"}, only with global dispersal. With local dispersal (\code{dispersal = 1}), \code{null = "metacommunity"} gave p < 0.05 for 47% of the plots of 10 x 10 cells in 20 neutral simulations of 30 x 30 cells after 1000 generations, and \code{null = "neutral"} for 6% (script \code{Code/Issues/204.R} in the package repository, where each simulation is compared with the other 19). Comparing a simulation with and without \code{null = "neutral"} thus shows how much of the clustering found with the usual null model comes from dispersal limitation.
#'
#' The plots of one simulation share its phylogeny and spatial structure, so their p-values are strongly dependent: in the 20 neutral simulations with local dispersal above, 6% of all plots had p < 0.05 with \code{null = "neutral"}, but the share per simulation was 0 in 14 simulations and up to 25% in others. The share of plots with small p within one simulation is therefore not a calibrated test; compare several simulations.
#'
#' Plots with a single species have no MPD; their \code{mpd}, \code{ses} and \code{p} are NA. A result with a single species, which has no phylogeny (see \code{\link{runSimulation}}), gives such rows for all its plots, without null communities. Null communities and plots of neutral simulations with a single species are left out of the null distributions; if fewer than two values remain, \code{ses} and \code{p} are NA. Plots, null communities and the seeds of the neutral simulations are drawn with R's random number generator; use \code{set.seed()} for reproducible results (also with \code{parallel}).
#' @return A data frame with one row per plot and result: the name of the result in \code{$Output} (\code{result}), its \code{generation}, \code{plotSize}, the number of the plot (\code{plot}), the position of its center (\code{x}, \code{y}, as in \code{\link{localPlots}}), the number of species (\code{richness}), \code{mpd}, the mean and standard deviation of the MPD of the null communities of step 1 (\code{nullMean}, \code{nullSd}), \code{sesMetacommunity}, \code{ses} and \code{p}. The null model is stored in the attribute \code{"null"}.
#' @seealso \code{\link{localPlots}}, \code{\link{highlightLocalPhylo}} to show the species of a plot in the phylogeny, \code{\link{plotPhylogeneticDispersion}} to plot the p-values of several simulations and plot sizes
#' @family phylogeny
#' @example /inst/examples/phylogeneticDispersion-help.R
#' @export
phylogeneticDispersion <- function(simu, which.result = NULL, plotSize = 10, nPlots = 20, nRep = 100,
                                   null = c("metacommunity", "neutral"), abundanceWeighted = TRUE,
                                   nSim = 10, nullSimu = NULL, parallel = FALSE) {
  if (!.isSimu(simu)) stop("simu must be an EcoPhyloSim object; for several simulations, use lapply().", call. = FALSE)
  results <- .whichResults(simu, which.result)
  null <- match.arg(null)
  if (null == "metacommunity" && !is.null(nullSimu)) warning("nullSimu is only used with null = \"neutral\".", call. = FALSE)
  checkmate::assert_int(plotSize, lower = 1, upper = min(dim(simu$Output[[1]]$specMat)))
  checkmate::assert_count(nPlots, positive = TRUE)
  checkmate::assert_int(nRep, lower = 2)
  checkmate::assert_flag(abundanceWeighted)
  gens <- modelGenerations(simu$Model)[results]
  step1 <- .step1(plotSize, nPlots, nRep, abundanceWeighted)

  out <- lapply(results, function(r) step1(simu$Output[[r]]))
  if (null == "metacommunity") {
    for (k in seq_along(out)) {
      out[[k]]$ses <- out[[k]]$sesMetacommunity
      out[[k]]$p <- out[[k]]$pMetacommunity
    }
  } else {
    # more reference plots than nPlots, so that small p-values are possible also for few plots
    neutral <- .neutralSes(simu, gens, .step1(plotSize, max(nPlots, 20), nRep, abundanceWeighted), nSim, nullSimu, parallel)
    for (k in seq_along(out)) {
      ref <- neutral[[k]][!is.na(neutral[[k]])]
      if (length(ref) < 2) warning("Fewer than two plots of the neutral simulations at generation ", gens[k],
                                   " have a standardized MPD, so ses and p are NA.", call. = FALSE)
      ok <- length(ref) >= 2 && stats::sd(ref) > 0
      s <- out[[k]]$sesMetacommunity
      out[[k]]$ses <- if (ok) (s - mean(ref)) / stats::sd(ref) else NA_real_
      out[[k]]$p <- if (length(ref) >= 2) .rankP(s, ref) else NA_real_
    }
  }
  resultNames <- if (is.null(names(simu$Output))) paste0("gen", gens) else names(simu$Output)[results] # objects before 0.3.3
  out <- lapply(seq_along(out), function(k) {
    d <- out[[k]]
    d$pMetacommunity <- NULL
    cbind(result = resultNames[k], generation = gens[k], plotSize = plotSize, d)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  attr(out, "null") <- null
  out
}

# step 1 as a function of a result; built here, so that it does not carry the simulation to parallel workers
.step1 <- function(plotSize, nPlots, nRep, weighted) {
  force(plotSize); force(nPlots); force(nRep); force(weighted)
  function(result) .mpdSes(result, plotSize, nPlots, nRep, weighted)
}

# step 1 of phylogeneticDispersion() for one result: MPD of random plots compared with null communities
# drawn from the abundances in the whole grid
.mpdSes <- function(result, plotSize, nPlots, nRep, weighted) {
  # a single species (phylogeny 0) has no MPD: rows of NA, so that other results are still computed
  single <- is.double(result$phylogeny)
  if (!single) dis <- .cophenetic(.dropFossil(result$phylogeny))
  lp <- localPlots(list(Output = list(result)), plotSize = plotSize, nPlots = nPlots, community = TRUE)
  com <- as.matrix(lp$communityTable)
  pos <- do.call(rbind, lp$positions)
  richness <- rowSums(com > 0)
  if (single)
    return(data.frame(plot = seq_len(nrow(com)), x = pos[, 1], y = pos[, 2], richness = unname(richness),
                      mpd = NA_real_, nullMean = NA_real_, nullSd = NA_real_, sesMetacommunity = NA_real_,
                      pMetacommunity = NA_real_))
  mpd <- picante::mpd(com, dis, abundance.weighted = weighted)
  mpd[richness < 2] <- NA # one species: no pairs (explicit, in case picante returns 0)
  abundance <- table(result$specMat)
  names(abundance) <- paste0("s", names(abundance))
  nullCom <- t(stats::rmultinom(nRep, size = plotSize^2, prob = abundance))
  nullMpd <- picante::mpd(nullCom, dis, abundance.weighted = weighted)
  nullMpd <- nullMpd[rowSums(nullCom > 0) >= 2]
  m <- if (length(nullMpd) >= 2) mean(nullMpd) else NA_real_
  s <- if (length(nullMpd) >= 2) stats::sd(nullMpd) else NA_real_
  data.frame(plot = seq_len(nrow(com)), x = pos[, 1], y = pos[, 2], richness = unname(richness),
             mpd = unname(mpd), nullMean = m, nullSd = s,
             sesMetacommunity = if (isTRUE(s > 0)) unname((mpd - m) / s) else NA_real_,
             pMetacommunity = if (length(nullMpd) >= 2) .rankP(unname(mpd), nullMpd) else NA_real_)
}

# rank p-value of each value of x among the values of a null distribution; NA for NA
.rankP <- function(x, ref) vapply(x, function(v) if (is.na(v)) NA_real_ else (1 + sum(ref <= v)) / (1 + length(ref)), numeric(1))

# step 1 for the plots of neutral simulations; a list with one vector of sesMetacommunity per generation
.neutralSes <- function(simu, gens, step1, nSim, nullSimu, parallel) {
  ses <- .sesAt(gens, step1)
  if (is.null(nullSimu)) {
    per <- runSimulationBatch(.neutralPars(simu, gens, nSim), parallel = parallel, strip = .seeded(ses), progress = FALSE)
  } else {
    if (.isSimu(nullSimu)) nullSimu <- list(nullSimu)
    if (!is.list(nullSimu) || !length(nullSimu) || !all(vapply(nullSimu, .isSimu, logical(1))))
      stop("nullSimu must be a list of EcoPhyloSim objects.", call. = FALSE)
    same <- vapply(nullSimu, function(ns) identical(dim(ns$Output[[1]]$specMat), dim(simu$Output[[1]]$specMat)), logical(1))
    if (!all(same)) stop("The simulations in nullSimu must have the same grid as simu.", call. = FALSE)
    setting <- function(m, name) {
      v <- format(if (is.null(m[[name]])) 0 else m[[name]])
      if (name == "dispersal" && v == "0") "global" else v # dispersal = 0 is global dispersal
    }
    for (name in c("dispersal", "specRate", "protracted", "fission"))
      if (any(vapply(nullSimu, function(ns) setting(ns$Model, name) != setting(simu$Model, name), logical(1))))
        warning("The simulations in nullSimu differ from simu in ", name, ", so the neutral reference may not match simu.",
                call. = FALSE)
    per <- lapply(nullSimu, ses)
  }
  lapply(seq_along(gens), function(k) unlist(lapply(per, `[[`, k)))
}

# sesMetacommunity of the plots of a neutral simulation at each of the generations gens
.sesAt <- function(gens, step1) {
  force(gens); force(step1)
  function(ns) lapply(gens, function(g) {
    r <- match(g, modelGenerations(ns$Model))
    if (is.na(r)) stop("nullSimu has no result at generation ", g, ".", call. = FALSE)
    # a single species has no phylogeny and no MPD; other errors (e.g. largeTree) are passed on
    if (!inherits(ns$Output[[r]]$phylogeny, "phylo")) return(NA_real_)
    step1(ns$Output[[r]])$sesMetacommunity
  })
}

# f with R's random numbers set to the seed of the simulation, so that the plots do not depend on the core
.seeded <- function(f) {
  force(f)
  function(ns) {
    localSeed(ns$Model$seed)
    f(ns)
  }
}

# parameters of nSim neutral simulations with the grid, dispersal and speciation of simu, recording the generations gens
.neutralPars <- function(simu, gens, nSim) {
  checkmate::assert_count(nSim, positive = TRUE)
  m <- simu$Model
  given <- function(name, default) if (is.null(m[[name]])) default else m[[name]]
  lapply(seq_len(nSim), function(i) createCompletePar(
    x = m$x, y = m$y, dispersal = m$dispersal, generations = sort(unique(gens)), specRate = m$specRate,
    protracted = given("protracted", 0), fission = given("fission", 0),
    prunePhylogeny = given("prunePhylogeny", TRUE), convertToBinaryTree = given("convertToBinaryTree", TRUE)))
}
