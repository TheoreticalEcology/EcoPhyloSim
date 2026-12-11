#' @title Phylogenetic Signal of the Traits
#' @description Computes Blomberg's K and its test for the mean traits of the species, with \code{\link[picante]{phylosignal}}.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; the species, trait and environment matrices and the phylogeny are used
#' @param which.result the results to use: \code{NULL} (default) for the last, indices of results, or \code{"all"}
#' @param nRep number of random permutations of the trait values among the tips for the test
#' @details The traits are the means of the individuals of each extant species (\code{\link{getAverageTraits}}). The tree contains the extant species, and polytomies are resolved with \code{ape::multi2di(random = FALSE)}, as for the phylogenetic statistics of \code{\link{calculateSummaryStatistics}}.
#'
#' \code{K} is Blomberg's K: 1 is the signal expected under Brownian motion along the tree, values below 1 indicate less signal and values above 1 more. \code{p} is the rank of the observed variance of the phylogenetically independent contrasts among it and the variances of \code{nRep} random permutations of the trait values among the tips, divided by \code{nRep + 1} (\code{PIC.variance.P} of \code{phylosignal()}); a small \code{p} indicates phylogenetic signal. The test uses random numbers; use \code{set.seed()} for reproducible results.
#'
#' The neutral trait has no effect on the model, but it is inherited and drifts along the tree, so it can also show a signal; it is the reference for a trait without selection, not for a trait without signal.
#'
#' \code{K} and \code{p} are \code{NA} for results with fewer than 3 species, without phylogeny or traits (e.g. from \code{\link{NeutralMod}}), for a trait with the same value in all species, and if \code{phylosignal()} fails (e.g. for tips with branches of length zero) or gives a K that is not finite.
#' @return A data frame with the columns \code{trait} (\code{envTrait}, \code{compTrait}, \code{neutralTrait}), \code{K} and \code{p}; with several results, the rows of all results with a column \code{generation}.
#' @references Blomberg, S. P., Garland, T., & Ives, A. R. (2003). Testing for phylogenetic signal in comparative data: behavioral traits are more labile. Evolution, 57(4), 717-745. \doi{10.1554/0014-3820(2003)057[0717:TFPSIC]2.0.CO;2}
#' @seealso \code{\link{getAverageTraits}}, \code{\link{plotTraitDistribution}}
#' @family species and traits
#' @example inst/examples/traitSignal-help.R
#' @export
traitSignal <- function(simu, which.result = NULL, nRep = 999) {
  if (!.isSimu(simu)) stop("simu must be an EcoPhyloSim object; for several simulations, use lapply().", call. = FALSE)
  checkmate::assert_count(nRep, positive = TRUE)
  results <- .whichResults(simu, which.result)
  out <- lapply(results, function(i) .traitSignal(simu$Output[[i]], nRep))
  if (length(results) == 1) return(out[[1]])
  gens <- modelGenerations(simu$Model)[results]
  out <- do.call(rbind, Map(function(g, d) cbind(generation = g, d), gens, out))
  rownames(out) <- NULL
  out
}

# Phylogenetic signal of the three traits of one result
.traitSignal <- function(result, nRep) {
  traits <- c("envTrait", "compTrait", "neutralTrait")
  out <- data.frame(trait = traits, K = NA_real_, p = NA_real_)
  phylo <- .extantTree(result)
  if (is.null(phylo) || is.null(result$traitMat)) return(out)
  means <- getAverageTraits(result, orderPhylo = FALSE)
  for (j in seq_along(traits)) {
    x <- setNames(means[[traits[j]]], paste0("s", means$species))[phylo$tip.label]
    if (length(unique(x)) < 2) next
    s <- tryCatch(picante::phylosignal(x, phylo, reps = nRep), error = function(e) NULL)
    if (!is.null(s) && is.finite(s$K)) out[j, c("K", "p")] <- c(s$K, s$PIC.variance.P)
  }
  out
}
