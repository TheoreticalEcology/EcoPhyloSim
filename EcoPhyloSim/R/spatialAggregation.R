#' @title Spatial Scale of Conspecific Aggregation
#' @description Computes how the probability that two cells hold the same species decreases with their distance, as a measure of the spatial scale of aggregation.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; only the species matrices (\code{specMat}) are used
#' @param which.result the results to use: \code{NULL} (default) for the last, indices of results, or \code{"all"}
#' @param distances integer distances in grid cells, at most half the shorter side of the grid; \code{NULL} (default) for 1, 2, 4, 8, ... below that limit and the limit itself (e.g. 1, 2, 4, 8, 15 for a grid of 30 x 30 cells)
#' @details For each distance \code{r}, \code{sameSpecies} is the share of pairs of cells at distance \code{r} along a row or a column that hold the same species. The grid is a torus, as in the model, so every cell has two such pairs per distance (to the right and below), and distances above half the side of the grid would repeat shorter ones. \code{sameSpecies} at distance 1 is the statistic \code{conspecificNeighbors} of \code{\link{calculateSummaryStatistics}}.
#'
#' \code{expected} is the value for a random placement of the same individuals, i.e. the probability that two different cells hold the same species, \eqn{\sum_i n_i (n_i - 1) / (N (N - 1))}{sum(n_i (n_i - 1)) / (N (N - 1))} for \eqn{n_i} individuals of species \eqn{i} and \eqn{N} cells. Values of \code{sameSpecies} above \code{expected} indicate aggregation at that distance; the distance at which they fall to \code{expected} is the spatial scale of aggregation. As \code{expected} is the mean over all pairs of cells, \code{sameSpecies} falls below it at large distances if conspecifics are aggregated at short ones. With local dispersal, offspring settle near their parents, so conspecifics are aggregated also in neutral simulations.
#' @return A data frame with the columns \code{distance}, \code{sameSpecies} and \code{expected}; with several results, the rows of all results with a column \code{generation}.
#' @seealso \code{\link{sac}} for the species area curve, \code{\link{localPlots}}
#' @family summary statistics
#' @example inst/examples/spatialAggregation-help.R
#' @export
spatialAggregation <- function(simu, which.result = NULL, distances = NULL) {
  if (!.isSimu(simu)) stop("simu must be an EcoPhyloSim object; for several simulations, use lapply().", call. = FALSE)
  results <- .whichResults(simu, which.result)
  maxDist <- floor(min(dim(simu$Output[[results[1]]]$specMat)) / 2)
  if (maxDist < 1) stop("The grid needs at least 2 cells in each direction.", call. = FALSE)
  if (is.null(distances)) distances <- unique(c(2^(0:floor(log2(maxDist))), maxDist))
  checkmate::assert_integerish(distances, lower = 1, upper = maxDist, any.missing = FALSE, min.len = 1, unique = TRUE)
  distances <- as.integer(distances)
  out <- lapply(results, function(i) {
    m <- simu$Output[[i]]$specMat
    n <- as.numeric(table(m))
    N <- length(m)
    data.frame(distance = distances, sameSpecies = vapply(distances, function(r) .sameSpecies(m, r), numeric(1)),
               expected = sum(n * (n - 1)) / (N * (N - 1)))
  })
  if (length(results) == 1) return(out[[1]])
  gens <- modelGenerations(simu$Model)[results]
  out <- do.call(rbind, Map(function(g, d) cbind(generation = g, d), gens, out))
  rownames(out) <- NULL
  out
}

# share of pairs of cells at distance r along rows and columns (torus) with the same species
.sameSpecies <- function(m, r) {
  shift <- function(dr, dc) m[(seq_len(nrow(m)) + dr - 1) %% nrow(m) + 1, (seq_len(ncol(m)) + dc - 1) %% ncol(m) + 1]
  mean(c(m == shift(r, 0), m == shift(0, r)))
}
