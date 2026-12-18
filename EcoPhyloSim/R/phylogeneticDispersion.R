#' @title Phylogenetic Dispersion of Local Plots
#' @description Tests whether the species in random local plots of a simulation are more closely (phylogenetic clustering) or more distantly related (overdispersion) than expected, from a phylogenetic diversity metric such as the mean pairwise phylogenetic distance (MPD, the default). By default, the expectation comes from random communities drawn from the abundances in the whole grid, as commonly done with field data. With \code{null = "neutral"}, it comes from neutral simulations with the same grid, dispersal and speciation rate, so that the clustering that dispersal limitation alone produces is not reported as clustering.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, e.g. from \code{\link{runSimulation}}
#' @param which.result the results to use: \code{NULL} (default) for the last, indices of results, or \code{"all"}
#' @param plotSize edge length of the square plots in grid cells
#' @param nPlots number of plots per result, placed at random (they can overlap); for \code{null = "neutral"}, each neutral simulation contributes \code{max(nPlots, 20)} plots to the reference (step 2 in Details)
#' @param nRep number of null communities (at least 2) to which the metric of the plots is compared (step 1 in Details): per result, or for metrics whose null communities keep the number of species, per plot
#' @param null the null model: \code{"metacommunity"} (default) or \code{"neutral"} (see Details). With local dispersal, \code{"metacommunity"} also reports the phylogenetic clustering that dispersal limitation alone produces; \code{"neutral"} separates it from the effects of other processes.
#' @param metric one or several of \code{"mpd"} (default), \code{"mntd"} and \code{"pd"} (see Details); several metrics give one row per metric and plot, and share the neutral simulations
#' @param abundanceWeighted logical, whether MPD and MNTD are weighted by the abundances of the species (see \code{\link[picante]{mpd}}); PD is not weighted
#' @param nSim number of neutral simulations for \code{null = "neutral"}, if \code{nullSimu} is not given
#' @param nullSimu optional, neutral simulations for \code{null = "neutral"} (a list of \code{EcoPhyloSim} objects, e.g. from \code{\link{runSimulationBatch}}), with the same grid as \code{simu} and results at the generations of the selected results; useful to reuse them for several simulations or plot sizes
#' @param parallel passed to \code{\link{runSimulationBatch}} for the neutral simulations
#' @details The metrics are computed for the extant species of a plot with \pkg{picante}:
#'
#' \itemize{
#'   \item \code{"mpd"}: mean pairwise phylogenetic distance (\code{\link[picante]{mpd}}), sensitive to clustering in the whole phylogeny; its standardized effect size is minus the net relatedness index (NRI).
#'   \item \code{"mntd"}: mean nearest taxon distance (\code{\link[picante]{mntd}}), sensitive to clustering near the tips; its standardized effect size is minus the nearest taxon index (NTI).
#'   \item \code{"pd"}: Faith's phylogenetic diversity, the total branch length connecting the species of the plot (\code{\link[picante]{pd}} without the root).
#' }
#'
#' The metrics differ in their null communities (see below) and, for MPD and MNTD, in the weighting by abundance; the weighted MPD of \pkg{picante} also counts pairs of individuals of the same species, so that it also responds to the dominance of single species. The shares of plots with small p are therefore not comparable between metrics. For an overview of further metrics, see Tucker et al. (2017).
#'
#' The dispersion is computed in up to two steps:
#'
#' \enumerate{
#'   \item \strong{Comparison with the metacommunity.} \code{nPlots} plots of \code{plotSize} x \code{plotSize} cells are placed at random with \code{\link{localPlots}}, and the metric of each plot is computed (\code{value}). It is compared with the metric of \code{nRep} null communities drawn from the abundances of the species in the whole grid, which give \code{nullMean} and \code{nullSd}. For MPD, the null communities have the number of individuals of the plot (a multinomial distribution; the null model of \code{\link{nullModel}}), and the same null communities are used for all plots of a result. MNTD and PD depend strongly on the number of species, and plots in dispersal-limited simulations often have fewer species than such null communities; their null communities therefore have the number of species of the plot, drawn one after another without replacement, each with a probability proportional to its abundance in the grid among the species not yet drawn, and given the abundances of the plot in random order, separately for each plot. The standardized effect size is \code{sesMetacommunity = (value - nullMean) / nullSd}. For \code{null = "metacommunity"}, \code{ses} is \code{sesMetacommunity}, and \code{p} is the rank of \code{value} among the values of the null communities, \eqn{p = (1 + \#\{null \le value\}) / (1 + n)}{p = (1 + #(null <= value)) / (1 + n)} for \eqn{n} null communities. A null community with the same value as the plot counts as smaller or equal, so that \code{p} is conservative if many null communities have the value of the plot, e.g. PD with only a few species in the grid.
#'   \item \strong{Calibration with neutral simulations.} The null communities of step 1 ignore space. With local dispersal, offspring settle near their parents and new species arise from single individuals, so related species occur close together also without environmental filtering or competition, and plots look clustered in step 1. For \code{null = "neutral"}, step 1 is also applied to \code{max(nPlots, 20)} plots of each neutral simulation (or each of \code{nullSimu}), at the generation of the result, with the same plot size and number of null communities. \code{sesMetacommunity} of the plots of \code{simu} is then compared with the pooled values of the plots of the neutral simulations: \code{ses} is standardized by their mean and standard deviation, and \code{p} is the rank as in step 1. This is done separately for each metric. The values of step 1 are used instead of the metric because the phylogenies, and thus its scale, differ between simulations. The smallest possible \code{p} is \eqn{1 / (1 + m)}{1 / (1 + m)} for \eqn{m}{m} reference plots, e.g. 1/201 with 10 neutral simulations and 20 plots each.
#' }
#'
#' The neutral simulations have the parameters \code{x}, \code{y}, \code{dispersal}, \code{specRate}, \code{protracted}, \code{fission}, \code{prunePhylogeny} and \code{convertToBinaryTree} of \code{simu}, and the defaults of \code{\link{createCompletePar}} otherwise (no environmental filtering, density dependence or red queen). They run up to the last generation of the selected results and take about as long as a neutral run of the same size, so pass them in \code{nullSimu} to reuse them.
#'
#' Small values of \code{p} (and negative values of \code{ses}) mean that the species in a plot are more closely related than expected (phylogenetic clustering), values of \code{p} near 1 (positive \code{ses}) that they are more distantly related (overdispersion). In neutral simulations, \code{p} is about uniformly distributed with \code{null = "neutral"}; with \code{null = "metacommunity"}, only with global dispersal. With local dispersal (\code{dispersal = 1}), \code{null = "metacommunity"} gave p < 0.05 for 47% of the plots of 10 x 10 cells in 20 neutral simulations of 30 x 30 cells after 1000 generations, and \code{null = "neutral"} for 6% (script \code{Code/Issues/204.R} in the package repository, where each simulation is compared with the other 19). Comparing a simulation with and without \code{null = "neutral"} thus shows how much of the clustering found with the usual null model comes from dispersal limitation.
#'
#' The plots of one simulation share its phylogeny and spatial structure, so their p-values are strongly dependent: in the 20 neutral simulations with local dispersal above, 6% of all plots had p < 0.05 with \code{null = "neutral"}, but the share per simulation was 0 in 14 simulations and up to 25% in others. The share of plots with small p within one simulation is therefore not a calibrated test; compare several simulations.
#'
#' Plots with a single species have no MPD or MNTD, and their PD without the root is not defined; their \code{value}, \code{ses} and \code{p} are NA for all metrics. A result with a single species, which has no phylogeny (see \code{\link{runSimulation}}), gives such rows for all its plots, without null communities. Null communities and plots of neutral simulations with a single species are left out of the null distributions; if fewer than two values remain, \code{ses} and \code{p} are NA. Plots, null communities and the seeds of the neutral simulations are drawn with R's random number generator; use \code{set.seed()} for reproducible results (also with \code{parallel}). With several metrics, the null communities of MNTD and PD use further random numbers, so that the plots of later results, the plots of the simulations in \code{nullSimu} and the seeds of the neutral simulations differ from those of a call with \code{metric = "mpd"} alone.
#' @return A data frame with one row per metric, plot and result: the name of the result in \code{$Output} (\code{result}), its \code{generation}, \code{plotSize}, the \code{metric}, the number of the plot (\code{plot}), the position of its center (\code{x}, \code{y}, as in \code{\link{localPlots}}), the number of species (\code{richness}), the metric of the plot (\code{value}), the mean and standard deviation of the metric of the null communities of step 1 (\code{nullMean}, \code{nullSd}), \code{sesMetacommunity}, \code{ses} and \code{p}. The null model is stored in the attribute \code{"null"}.
#' @references Tucker, C. M., Cadotte, M. W., Carvalho, S. B., et al. (2017) A guide to phylogenetic metrics for conservation, community ecology and macroecology. Biological Reviews 92, 698-715. \doi{10.1111/brv.12252}
#' @seealso \code{\link{localPlots}}, \code{\link{highlightLocalPhylo}} to show the species of a plot in the phylogeny, \code{\link{plotPhylogeneticDispersion}} to plot the p-values of several simulations and plot sizes
#' @family phylogeny
#' @example /inst/examples/phylogeneticDispersion-help.R
#' @export
phylogeneticDispersion <- function(simu, which.result = NULL, plotSize = 10, nPlots = 20, nRep = 100,
                                   null = c("metacommunity", "neutral"), metric = "mpd", abundanceWeighted = TRUE,
                                   nSim = 10, nullSimu = NULL, parallel = FALSE) {
  if (!.isSimu(simu)) stop("simu must be an EcoPhyloSim object; for several simulations, use lapply().", call. = FALSE)
  results <- .whichResults(simu, which.result)
  null <- match.arg(null)
  checkmate::assert_subset(metric, names(.metrics()), empty.ok = FALSE)
  metric <- unique(metric)
  if (null == "metacommunity" && !is.null(nullSimu)) warning("nullSimu is only used with null = \"neutral\".", call. = FALSE)
  checkmate::assert_int(plotSize, lower = 1, upper = min(dim(simu$Output[[1]]$specMat)))
  checkmate::assert_count(nPlots, positive = TRUE)
  checkmate::assert_int(nRep, lower = 2)
  checkmate::assert_flag(abundanceWeighted)
  gens <- modelGenerations(simu$Model)[results]
  step1 <- .step1(plotSize, nPlots, nRep, abundanceWeighted, metric)

  out <- lapply(results, function(r) step1(simu$Output[[r]]))
  if (null == "metacommunity") {
    for (k in seq_along(out)) {
      out[[k]]$ses <- out[[k]]$sesMetacommunity
      out[[k]]$p <- out[[k]]$pMetacommunity
    }
  } else {
    # more reference plots than nPlots, so that small p-values are possible also for few plots
    neutral <- .neutralSes(simu, gens, .step1(plotSize, max(nPlots, 20), nRep, abundanceWeighted, metric), nSim, nullSimu, parallel)
    for (k in seq_along(out)) {
      out[[k]]$ses <- out[[k]]$p <- NA_real_
      for (m in metric) {
        ref <- neutral[[k]]$sesMetacommunity[neutral[[k]]$metric == m]
        ref <- ref[!is.na(ref)]
        if (length(ref) < 2) warning("Fewer than two plots of the neutral simulations at generation ", gens[k],
                                     " have a standardized ", m, ", so ses and p are NA.", call. = FALSE)
        rows <- out[[k]]$metric == m
        s <- out[[k]]$sesMetacommunity[rows]
        if (length(ref) >= 2 && stats::sd(ref) > 0) out[[k]]$ses[rows] <- (s - mean(ref)) / stats::sd(ref)
        if (length(ref) >= 2) out[[k]]$p[rows] <- .rankP(s, ref)
      }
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

# The metrics of phylogeneticDispersion(); a new metric is a new entry (#204), e.g. picante::psv(),
# picante::pse() or picante::raoD().
# fun(com, phy, dis, weighted): one value per row of com (plots x species, columns named as the tips of phy;
#   dis are the cophenetic distances, if distance = TRUE)
# weighted: NA if abundanceWeighted applies, otherwise the fixed weighting
# null: "multinomial" for metrics that hardly depend on the number of species (null communities with the number of
#   individuals of the plot, drawn from the whole grid), "richness" for metrics that do (null communities with the
#   number of species of the plot)
.metrics <- function() list( # a function, so that R CMD check sees the use of picante
  mpd = list(fun = function(com, phy, dis, weighted) picante::mpd(com, dis, abundance.weighted = weighted),
             weighted = NA, null = "multinomial", distance = TRUE),
  mntd = list(fun = function(com, phy, dis, weighted) picante::mntd(com, dis, abundance.weighted = weighted),
              weighted = NA, null = "richness", distance = TRUE),
  pd = list(fun = function(com, phy, dis, weighted) picante::pd(com, phy, include.root = FALSE)$PD,
            weighted = FALSE, null = "richness", distance = FALSE)
)

# step 1 as a function of a result; built here, so that it does not carry the simulation to parallel workers
.step1 <- function(plotSize, nPlots, nRep, weighted, metric = "mpd") {
  force(plotSize); force(nPlots); force(nRep); force(weighted); force(metric)
  function(result) .metricSes(result, plotSize, nPlots, nRep, weighted, metric)
}

# step 1 of phylogeneticDispersion() for one result: the metrics of random plots compared with null communities
# drawn from the abundances in the whole grid; one row per metric and plot
.metricSes <- function(result, plotSize, nPlots, nRep, weighted, metric = "mpd") {
  lp <- localPlots(list(Output = list(result)), plotSize = plotSize, nPlots = nPlots, community = TRUE)
  com <- as.matrix(lp$communityTable)
  pos <- do.call(rbind, lp$positions)
  richness <- unname(rowSums(com > 0))
  frame <- function(m, value, nullMean, nullSd, ses, p)
    data.frame(metric = m, plot = seq_len(nrow(com)), x = pos[, 1], y = pos[, 2], richness = richness, value = value,
               nullMean = nullMean, nullSd = nullSd, sesMetacommunity = ses, pMetacommunity = p)
  # a single species (phylogeny 0) has no value: rows of NA, so that other results are still computed
  if (is.double(result$phylogeny))
    return(do.call(rbind, lapply(metric, function(m) frame(m, NA_real_, NA_real_, NA_real_, NA_real_, NA_real_))))
  phy <- .dropFossil(result$phylogeny)
  metrics <- .metrics()[metric]
  dis <- if (any(vapply(metrics, `[[`, logical(1), "distance"))) .cophenetic(phy)
  abundance <- table(result$specMat)
  names(abundance) <- paste0("s", names(abundance))
  # drawn in this order, so that the random numbers for metric = "mpd" are those of nullModel()
  types <- vapply(metrics, `[[`, character(1), "null")
  multinomial <- if (any(types == "multinomial")) t(stats::rmultinom(nRep, size = plotSize^2, prob = abundance))
  rich <- if (any(types == "richness")) .richnessNull(com, abundance, nRep)
  ok <- richness >= 2 # one species: no pairs, no branch length (explicit, in case a metric returns 0)
  do.call(rbind, lapply(metric, function(m) {
    def <- metrics[[m]]
    w <- if (is.na(def$weighted)) weighted else def$weighted
    value <- rep(NA_real_, nrow(com))
    if (any(ok)) value[ok] <- def$fun(com[ok, , drop = FALSE], phy, dis, w)
    if (def$null == "multinomial") {
      nullValue <- def$fun(multinomial, phy, dis, w)[rowSums(multinomial > 0) >= 2]
      nullValue <- matrix(nullValue, nrow(com), length(nullValue), byrow = TRUE) # the same for all plots
    } else {
      nullValue <- matrix(NA_real_, nrow(com), nRep)
      if (any(ok)) nullValue[ok, ] <- matrix(def$fun(rich, phy, dis, w), ncol = nRep, byrow = TRUE) # rows plot by plot
    }
    enough <- ncol(nullValue) >= 2 & rowSums(!is.na(nullValue)) >= 2
    m1 <- ifelse(enough, apply(nullValue, 1, mean), NA_real_)
    s1 <- ifelse(enough, apply(nullValue, 1, stats::sd), NA_real_)
    frame(m, value, m1, s1, ifelse(s1 > 0, (value - m1) / s1, NA_real_),
          ifelse(enough, vapply(seq_along(value), function(i) .rankP(value[i], nullValue[i, ]), numeric(1)), NA_real_))
  }))
}

# null communities with the number of species of each plot with at least two species: nRep per plot (rows
# plot by plot), species drawn without replacement with probabilities proportional to their abundance in the
# whole grid, and given the abundances of the plot in random order
.richnessNull <- function(com, abundance, nRep) {
  plots <- which(rowSums(com > 0) >= 2)
  out <- matrix(0, length(plots) * nRep, length(abundance), dimnames = list(NULL, names(abundance)))
  row <- 0
  for (i in plots) {
    a <- com[i, com[i, ] > 0]
    for (j in seq_len(nRep)) {
      row <- row + 1
      out[row, sample(names(abundance), length(a), prob = abundance)] <- a[sample.int(length(a))]
    }
  }
  out
}

# rank p-value of each value of x among the values of a null distribution; NA for NA
.rankP <- function(x, ref) vapply(x, function(v) if (is.na(v)) NA_real_ else (1 + sum(ref <= v)) / (1 + length(ref)), numeric(1))

# step 1 for the plots of neutral simulations; a list with one data frame (metric, sesMetacommunity) per generation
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
  lapply(seq_along(gens), function(k) do.call(rbind, lapply(per, `[[`, k)))
}

# metric and sesMetacommunity of the plots of a neutral simulation at each of the generations gens
.sesAt <- function(gens, step1) {
  force(gens); force(step1)
  function(ns) lapply(gens, function(g) {
    r <- match(g, modelGenerations(ns$Model))
    if (is.na(r)) stop("nullSimu has no result at generation ", g, ".", call. = FALSE)
    # a single species has no phylogeny and no values; other errors (e.g. largeTree) are passed on
    if (!inherits(ns$Output[[r]]$phylogeny, "phylo")) return(NULL)
    step1(ns$Output[[r]])[, c("metric", "sesMetacommunity")]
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
