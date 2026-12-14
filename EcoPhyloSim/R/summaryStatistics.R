
#' @title Summary Statistics of a Simulation
#' @description Calculates summary statistics of one or several results of a simulation of class "EcoPhyloSim".
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}.
#' @param which.result Integer or integer vector, the results (recorded generations) to use; by default (NULL), the last result; "all" uses all results.
#' @param statistics Character, the name of a set of statistics ("descriptive", the default, or "legacy") or a vector of names of statistics of the descriptive set (see Details).
#' @param strict Deprecated. Use \code{complete.cases()} on the returned data frame instead.
#' @param simulation Deprecated name of \code{simu}.
#' @details The descriptive set contains the following statistics, which describe the community and use no random numbers:
#' \describe{
#'   \item{richness}{Number of species.}
#'   \item{shannon}{Shannon index of the species abundances, \code{-sum(p * log(p))}.}
#'   \item{conspecificNeighbors}{Share of the 4 neighbors of a cell (torus) that belong to the same species.}
#'   \item{corTraitEnv}{Correlation between the environmental trait of the individuals and the environment of their cells; NA if the environment is constant.}
#'   \item{colless}{Yule-normalized Colless index of the extant species (see \code{\link{collessImbalance}}); NA for fewer than 3 species.}
#'   \item{gamma}{Gamma statistic of the extant species (see \code{\link[ape]{gammaStat}}); NA for fewer than 3 species.}
#'   \item{meanSpeciesAge}{Mean age of the species in generations, estimated from the species IDs: IDs are counted up at each speciation, so the age of species i at generation G is approximately \code{G * (1 - i / max(ID))}, assuming a constant rate of speciation. NA if only one species is left.}
#' }
#' corTraitEnv is NA without traits (\code{\link{NeutralMod}}), and the phylogenetic statistics and meanSpeciesAge without a phylogeny (one species, or \code{NeutralMod}). For the phylogenetic statistics, the tree contains the extant species, and polytomies are resolved with \code{ape::multi2di(random = FALSE)}. The vignette "EcoPhyloSim model: processes and community patterns" (\code{vignette("ModelDescription", package = "EcoPhyloSim")}) shows how these statistics respond to the processes of the model.
#'
#' The set "legacy" contains the statistics of versions before 0.3.3 (dispersion is computed differently since 0.3.3, see below); it is deprecated and will be removed in version 0.4 and can only be selected as a whole:
#' \describe{
#'   \item{racAuc}{Area under the Rank Abundance Curve (see \code{\link{rac}}).}
#'   \item{sacAuc}{Area under the Species Area Curve (see \code{\link{sac}}).}
#'   \item{alphaDiversity}{Mean local (alpha) species richness.}
#'   \item{betaDiversity}{Mean beta diversity (see \code{\link[vegan]{betadiver}}).}
#'   \item{gammaDiversity}{Total species richness of the community.}
#'   \item{imbalance}{Yule-normalized Colless index of phylogenetic imbalance.}
#'   \item{dispersion}{Mean standardized effect size of the mean pairwise phylogenetic distance (MPD, not weighted by abundance) of the extant species in 20 plots of 10 x 10 cells (drawn separately from those of alphaDiversity and betaDiversity), compared with null communities drawn from the abundances in the whole grid: the mean of \code{sesMetacommunity} of \code{\link{phylogeneticDispersion}} with \code{null = "metacommunity"} and \code{nRep = 999} (since version 0.3.3; before, \code{\link[picante]{ses.mpd}} with \code{null.model = "taxa.labels"}). It is meant for comparing simulations, not as a test for phylogenetic clustering (see \code{phylogeneticDispersion()}).}
#'   \item{gammaStatistics}{Gamma statistic (see \code{\link[ape]{gammaStat}}) testing for deviation from a constant diversification rate.}
#'   \item{meanEdgeLength}{Mean branch length of the phylogeny (formerly meanNodeAge).}
#'   \item{varPart_1}{Variance in community composition explained by environment (see \code{\link[vegan]{varpart}}).}
#'   \item{varPart_2}{Variance in community composition explained by competition (see \code{\link[vegan]{varpart}}).}
#'   \item{ce}{Clark-Evans index of spatial clustering.}
#'   \item{nb8}{Index of local species clustering among neighboring grid cells.}
#'   \item{envSorting}{Share of the variance of the environment across all cells that is explained by species identity, 1 - sum((e - e_s)^2) / sum((e - mean(e))^2), where e is the environment of a cell and e_s the mean environment of the cells occupied by its species. 0 if all species occupy the same mix of environments, 1 if each species occupies a single environmental value; NA if the environment is constant. Without environmental sorting, the expected value is about (S - 1) / (N - 1) for S species in N cells, so it increases with the number of species; with local dispersal, spatial clustering alone gives values above 0.}
#' }
#' The phylogenetic statistics (imbalance, dispersion, gammaStatistics, meanEdgeLength) use only the extant species; for imbalance and gammaStatistics, polytomies are resolved with \code{ape::multi2di(random = FALSE)}. sacAuc, alphaDiversity, betaDiversity, dispersion, varPart_1 and varPart_2 use random numbers; use \code{set.seed()} for reproducible results (\code{\link{runSimulation}} sets R's seed from the \code{seed} parameter). These six statistics use square plots of fixed size, independent of the grid size (plot sizes 1 to 15 cells for sacAuc, 20 random plots of 10 x 10 cells for the others); on grids with fewer than 15 cells in x or y, they are NA, with a message. On Windows, dispersion is NA, with a message, for trees with more than 23170 extant species (in a binary tree), where the phylogenetic distances cannot be computed.
#'
#' If \code{calculateSummaries = TRUE} in \code{\link{createCompletePar}}, \code{\link{runSimulation}} stores the descriptive statistics of the last result in its element \code{summaries} of \code{$Output}.
#' @return A data frame with one row per result: the name of the result in \code{$Output} (\code{result}), its \code{generation}, and one column per statistic.
#' @seealso \code{summary()} of a simulation (see \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}) for a short overview, and \code{\link{simulateReferenceTable}} for the statistics of many simulations.
#' @family summary statistics
#' @example /inst/examples/summaryStatistics-help.R
#' @export
calculateSummaryStatistics <- function(simu, which.result = NULL, statistics = "descriptive", strict, simulation) {
  simu <- renamedArg(simu, simulation, missing(simu), missing(simulation), "simu", "simulation")
  which.result <- .whichResults(simu, which.result)
  legacy <- identical(statistics, "legacy")
  if (!legacy) {
    if (identical(statistics, "descriptive")) statistics <- names(.descriptiveStats)
    checkmate::assert_subset(statistics, names(.descriptiveStats), empty.ok = FALSE)
  } else {
    .warnOnce("legacy", "statistics = \"legacy\" is deprecated and will be removed in version 0.4; ",
              "use the descriptive statistics or select them by name (see ?calculateSummaryStatistics).")
  }
  gens <- modelGenerations(simu$Model)
  rows <- lapply(which.result, function(i) {
    stats <- if (legacy) .legacySummaries(simu, which.result = i)
             else lapply(.descriptiveStats[statistics], function(f) f(simu$Output[[i]], gens[i]))
    data.frame(result = if (is.null(names(simu$Output))) paste0("gen", gens[i]) else names(simu$Output)[i],
               generation = gens[i], stats, check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  if (!missing(strict)) {
    .warnOnce("strict", "Argument 'strict' is deprecated; use complete.cases() on the result instead.")
    if (isTRUE(strict)) out <- out[stats::complete.cases(out), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

# tree of the extant species of a result, with polytomies resolved; NULL for fewer than 3 species
.extantTree <- function(result) {
  if (!inherits(result$phylogeny, "phylo")) return(NULL)
  phylo <- tryCatch(ape::multi2di(ape::keep.tip(result$phylogeny, paste0("s", unique(c(result$specMat)))),
                                  random = FALSE), error = function(e) NULL)
  if (is.null(phylo) || ape::Ntip(phylo) < 3) NULL else phylo
}

# statistics of the descriptive set (#203), each a function of one result and its generation;
# the same definitions as the indicators of the vignette "EcoPhyloSim model" (data-raw/model-behavior)
.descriptiveStats <- list(
  richness = function(result, generation) length(unique(c(result$specMat))),
  shannon = function(result, generation) {
    p <- as.vector(table(result$specMat)) / length(result$specMat)
    -sum(p * log(p))
  },
  conspecificNeighbors = function(result, generation) {
    m <- result$specMat
    shift <- function(dr, dc) m[(seq_len(nrow(m)) + dr - 1) %% nrow(m) + 1, (seq_len(ncol(m)) + dc - 1) %% ncol(m) + 1]
    mean(c(m == shift(1, 0), m == shift(0, 1)))
  },
  corTraitEnv = function(result, generation) {
    if (is.null(result$traitMat) || is.null(result$envMat)) return(NA_real_) # e.g. NeutralMod()
    suppressWarnings(stats::cor(c(result$traitMat), c(result$envMat)))
  },
  colless = function(result, generation) {
    phylo <- .extantTree(result)
    if (is.null(phylo)) NA_real_ else tryCatch(.collessIndex(phylo, norm = "yule"), error = function(e) NA_real_)
  },
  gamma = function(result, generation) {
    phylo <- .extantTree(result)
    if (is.null(phylo)) NA_real_ else tryCatch(ape::gammaStat(phylo), error = function(e) NA_real_)
  },
  meanSpeciesAge = function(result, generation) {
    if (!inherits(result$phylogeny, "phylo")) return(NA_real_)
    id <- as.integer(names(table(result$specMat)))
    mean(generation * (1 - id / max(as.integer(sub("s", "", result$phylogeny$tip.label)), id)))
  }
)

# statistics of versions before 0.3.3 (set "legacy" of calculateSummaryStatistics()), as a list
.legacySummaries <- function(simulation, strict=FALSE, which.result=NULL) {
  summaryStatistics <- list(racAuc=NA,
                            sacAuc=NA,
                            alphaDiversity = NA,
                            betaDiversity = NA,
                            gammaDiversity = NA,
                            imbalance = NA,
                            dispersion = NA,
                            gammaStatistics = NA,
                            meanEdgeLength = NA,
                            varPart_1 = NA,
                            varPart_2 = NA,
                            ce = NA,
                            nb8 = NA,
                            envSorting = NA)
  
  # use one result for all statistics (fixes #134)
  checkmate::assert_int(which.result, lower = 1, upper = length(simulation$Output), null.ok = TRUE)
  if (is.null(which.result)) which.result <- length(simulation$Output)
  result <- simulation$Output[[which.result]]
  
  # TODO: implement special case: only 1 species
  if (is.double(result$phylogeny)) {
    return(summaryStatistics)
  }
  
  # area under the curve by the trapezoidal rule, as MESS::auc() (#167)
  auc <- function(x, y) {
    if (length(x) < 2) return(NA)
    o <- order(x)
    sum(diff(x[o]) * (y[o][-1] + y[o][-length(y)])) / 2
  }

  # RAC
  rac <- rac(simulation, which.result = which.result, plot = FALSE)
  summaryStatistics$racAuc <- auc(x = rac$Rank,
                                  y = rac$Abundance)
  
  # statistics from random plots need at least 15 cells in x and y (fixes #157)
  plotStats <- min(dim(result$specMat)) >= 15
  if (!plotStats) message("The grid (", ncol(result$specMat), " x ", nrow(result$specMat), " cells) has fewer than 15 cells in x or y, ",
                          "so sacAuc, alphaDiversity, betaDiversity, dispersion, varPart_1 and varPart_2 are NA.")

  if (plotStats) {
    # SAC
    sac <- sac(simulation, which.result = which.result, plotSize = seq(1,15), plot = F)
    summaryStatistics$sacAuc <- auc(x = sac$size,
                                    y = sac$sr.Mean)
  
  
    # alpha and beta diversity
  
    # Draw random plots
    # TODO: let the user chose the plot size and number of plots
    nSubPlots <- 20
    sizeSubPlots <- 10
  
    plots <- localPlots(simulation,
                        which.result = which.result,
                        nPlots = nSubPlots,
                        plotSize = sizeSubPlots,
                        plot = F,
                        community = T)
  
    # alpha diversity
    # in this case alpha diversity = mean number of species per subplot
    summaryStatistics$alphaDiversity <- mean(rowSums(plots$communityTable>0))
  
    # beta diversity
    # uses vegan's beta diversity function
    # see betadiver(help=TRUE)
    # TODO: let the user chose the method
    method = 1
    summaryStatistics$betaDiversity <- mean(vegan::betadiver(plots$communityTable,
                                                             method=method))
  }
  
  # gamma diversity
  summaryStatistics$gammaDiversity <- gammaDiversity(result)
  
  # phylogenetic statistics use the extant species only
  extant <- .dropFossil(result$phylogeny)

  # phylogenetic imbalance
  # Colless index (Yule-normalized), computed internally (see collessImbalance.R).
  # Previously relied on apTreeshape, which was archived from CRAN.
  summaryStatistics$imbalance <- .collessIndex(extant, norm = "yule")

  # phylogenetic dispersion
  # mean standardized MPD of 20 plots of 10 x 10 cells, step 1 of phylogeneticDispersion() (#204);
  # as a summary statistic it is only compared between simulations, so the neutral calibration
  # (step 2, which runs further simulations) is not needed.
  # The species pool is the extant species, also with prunePhylogeny = FALSE (#168).
  classed <- if (.isSimu(simulation)) simulation else structure(simulation, class = c("EcoPhyloSim", class(simulation))) # also unclassed lists
  disp <- if (plotStats) tryCatch(
    phylogeneticDispersion(classed, which.result = which.result, plotSize = sizeSubPlots, nPlots = nSubPlots,
                           nRep = 999, null = "metacommunity", abundanceWeighted = FALSE),
    largeTree = function(e) { message(conditionMessage(e), " So dispersion is NA."); NULL })
  if (!is.null(disp)) summaryStatistics$dispersion <- mean(disp$sesMetacommunity, na.rm = TRUE)
  
  # gamma statistics
  # uses ape's implementation of the gammaStatistics
  # attention: only works on ultrametric trees
  summaryStatistics$gammaStatistics <- .gammaStat(extant)
  
  # mean node age
  summaryStatistics$meanEdgeLength <- mean(extant$edge.length)
  
  
  # variation partitioning
  if (plotStats) {
    env <- data.frame(unlist(lapply(plots$envPlots, mean)))
    comp <- data.frame(unlist(lapply(plots$compPlots, mean)))
  
    mod <- vegan::varpart(plots$communityTable, env, comp)
  
    summaryStatistics$varPart_1 <- mod$part$fract$Adj.R.squared[1]
    summaryStatistics$varPart_2 <- mod$part$fract$Adj.R.squared[2]
  }
  
  
  # Clark Evans
  summaryStatistics$ce <- clarkEvans(result$specMat, correction="Donnelly")
  
  # nb8
  summaryStatistics$nb8 <- nb8Idx(result$specMat)
  
  # environmental sorting of species (replaces GLM coefficients that were NaN under strong filtering, #126)
  summaryStatistics$envSorting <- envSorting(result)
  
  if (strict == TRUE) {
    if (sum(is.na(summaryStatistics)) > 0) {
      summaryStatistics <- NA
    }
  }
  
  return(summaryStatistics)
}

gammaDiversity <- function(result, q=0){
  spec_vector <- c(result$specMat)
  specs <- unique(spec_vector)
  n_specs <- length(specs)
  
  if (q == 0) return(n_specs)
  
  n_individuals <- length(spec_vector)
  
  prop_abundances <- rep(NA, length(specs))
  
  for(i in 1:length(specs)){
    prop_abundances[i] <- sum(spec_vector == specs[i]) / n_individuals
  }
  
  gamma <- prop_abundances * prop_abundances^(q-1)
  gamma <- sum(gamma)^(1/(q-1))
  gamma <- 1/gamma
  return(gamma)
}

clarkEvans <- function (mat, ...) {
  nCol <- ncol(mat)
  nRow <- nrow(mat)
  
  ids <- unique(as.vector(mat))
  ceSum <- 0
  n <- 0
  
  for (i in 1:length(ids)) {
    pos <- which(mat == ids[i])
    col <- ceiling(pos / nRow)
    row <- (pos - 1) %% nRow + 1 # fixes #163 (wrong row index)
    pp <- spatstat.geom::ppp(x=col, y=row, window=spatstat.geom::owin(xrange = c(0, nCol), yrange = c(0, nRow)))
    ce <- spatstat.explore::clarkevans(pp, ...)
    if (!is.infinite(ce) && !is.na(ce) && !is.nan(ce)) {
      ceSum <- ceSum + ce
      n <- n + 1
    }
  }
  if (n == 0) return(NA_real_)
  return(ceSum/n)
}

getNeighbours8 <- function(x, y, mat, nCol=NULL, nRow=NULL, isTorus=TRUE) {
  if (is.null(nCol)) nCol <- ncol(mat)
  if (is.null(nRow)) nRow <- nrow(mat)
  
  neighbours <- vector("numeric")
  
  for (yOffset in c(-1, 0, 1)) {
    for (xOffset in c(-1, 0, 1)) {
      if (!(yOffset == 0 && xOffset == 0)) {
        xPos <- x + xOffset
        yPos <- y + yOffset
        
        if (xPos > nCol || xPos < 1 || yPos > nRow || yPos < 1) {
          if (isTorus != TRUE) next
        }
        
        if (xPos > nCol) {
          xPos <- xPos - nCol
        } else if (xPos < 1) {
          xPos <- nCol - xPos
        }
        
        if (yPos > nRow) {
          yPos <- yPos - nRow
        } else if (yPos < 1) {
          yPos <- nRow - yPos
        }
        
        neighbours <- append(neighbours, mat[yPos, xPos])
      }
    }
  }
  return(neighbours)
}

nb8Idx <- function (mat) {
  nCol <- ncol(mat)
  nRow <- nrow(mat)
  n <- nRow * nCol
  
  ids <- unique(as.vector(mat))
  
  id_freqs <- vector(mode = "numeric", length = length(ids))
  for (i in 1:length(ids)) {
    id_freqs[i] <- sum(mat == ids[i])
  }
  
  nbRates <- vector("numeric", length(ids))
  names(nbRates) <- ids
  
  for (row in 1:nRow) {
    for (col in 1:nCol) {
      id <- mat[row, col]
      nbrs <- getNeighbours8(col, row, mat, nRow = nRow, nCol = nCol)
      
      r <- sum(id == nbrs) / length(nbrs)
      r <- r / id_freqs[which(ids == id)]
      nbRates[as.character(id)] <- nbRates[as.character(id)] + r
    }
  }
  
  return(sum(nbRates))
}

envSorting <- function (result) {
  env <- as.vector(result$envMat)
  totalSS <- sum((env - mean(env))^2)
  if (length(unique(env)) < 2) return(NA_real_) # constant environment
  1 - sum((env - stats::ave(env, as.vector(result$specMat)))^2) / totalSS
}


