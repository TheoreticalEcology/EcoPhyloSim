#' @title Colless' Imbalance of the Phylogeny
#' @description Calculates Colless' index of imbalance of the phylogeny of a simulation result.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param useApTreeshape Deprecated and ignored. The Colless index is now computed internally; the (archived) apTreeshape package is no longer required. Kept only for backward compatibility. Note that \code{useApTreeshape = FALSE} previously returned the normalized index \code{2 * sum / ((n - 1) * (n - 2))}; this normalization is no longer available.
#' @param norm Normalization: Either NULL (raw Colless index), "yule" or "pda".
#' @param dropFossils Logical, if TRUE (default), extinct lineages are removed with \code{ape::drop.fossil} before the index is computed.
#' @return Colless' index, a number. For a result with only one species, which has no phylogeny, the function stops with an error.
#' @details Multifurcations are resolved deterministically (\code{random = FALSE}) with \code{\link[ape]{multi2di}} before the index is computed, because the Colless index is only defined for binary trees.
#' @references Colless, D. H. "Review of phylogenetics: the theory and practice of phylogenetic systematics." Syst. Zool 31 (1982): 100-104.
#' @seealso \code{summary()} of a simulation (see \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}) and \code{\link{calculateSummaryStatistics}}, which report the Yule-normalized index (\code{norm = "yule"}).
#' @family phylogeny
#' @family summary statistics
#' @example inst/examples/collessImbalance-help.R
#' @export

collessImbalance <- function(simu, which.result = NULL, useApTreeshape = FALSE, norm = NULL, dropFossils = TRUE){
  which.result <- .whichResult(simu, which.result)
  phylo <- simu$Output[[which.result]]$phylogeny

  if (dropFossils == TRUE) {
    phylo <- .dropFossil(phylo)
  }

  if (isTRUE(useApTreeshape)) {
    .warnOnce("useApTreeshape", "'useApTreeshape' is deprecated: apTreeshape was archived from CRAN. ",
              "The Colless index is now computed internally.")
  }

  return(.collessIndex(phylo, norm = norm))
}


# Internal helper: Colless' imbalance index computed directly from an ape
# 'phylo' object, reproducing the definitions used by the (archived)
# apTreeshape::colless function (norm = NULL, "yule" or "pda").
.collessIndex <- function(phy, norm = NULL) {
  if (!inherits(phy, "phylo"))
    stop("object \"phy\" is not of class \"phylo\"")

  # The Colless index is only defined for binary trees: resolve polytomies.
  phy <- ape::multi2di(phy, random = FALSE)

  n <- length(phy$tip.label)
  if (n < 2) return(NA_real_)

  # Number of descending tips for every node (tips themselves count as 1).
  nTips <- ape::node.depth(phy)

  internal <- (n + 1):(n + phy$Nnode)
  ic <- 0
  for (nd in internal) {
    children <- phy$edge[phy$edge[, 1] == nd, 2]
    if (length(children) == 2L) {
      ic <- ic + abs(nTips[children[1]] - nTips[children[2]])
    }
  }

  if (is.null(norm)) return(as.numeric(ic))

  if (identical(norm, "yule")) {
    # Expected Colless index under the Yule model (Euler-Mascheroni constant).
    EICN <- n * log(n) + (0.5772156649015329 - 1 - log(2)) * n
    return(as.numeric((ic - EICN) / n))
  }

  if (identical(norm, "pda")) {
    return(as.numeric(ic / n^(1.5)))
  }

  stop("'norm' must be NULL, \"yule\" or \"pda\"")
}
