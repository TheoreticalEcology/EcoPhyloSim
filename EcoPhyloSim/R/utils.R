#' @title Species IDs of a Simulation Result
#' @description Extracts the IDs of the species present in a result of a simulation.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}.
#' @param which.result Integer or integer vector, the results (recorded generations) to use; by default (NULL), the last result; "all" uses all results.
#' @param sim Deprecated name of \code{simu}.
#' @return For one result, a vector of the species IDs; for several results, a data frame with the columns \code{result} (the name of the result in \code{simu$Output}, e.g. "gen1000"), \code{generation} and \code{species}. In version 0.3.3, \code{result} was missing.
#' @family species and traits
#' @example inst/examples/utils-getSpecies-help.R
#' @export
getSpecies <- function (simu, which.result = NULL, sim) {
  simu <- renamedArg(simu, sim, missing(simu), missing(sim), "simu", "sim")
  which.result <- .whichResults(simu, which.result)
  ids <- function(o) unique(as.vector(o$specMat))
  if (length(which.result) == 1) return(ids(simu$Output[[which.result]]))
  .perResult(simu, which.result, function(o) data.frame(species = ids(o)))
}

#' @title Deprecated: Traits of the Individuals of a Species
#' @description Deprecated; use \code{\link{getSpeciesTraits}}, which returns all three traits. Extracts one trait of the individuals of a species.
#' @param sim EcoPhyloSim object
#' @param speciesID Integer, species ID
#' @param trait String, determining which trait should be returned ("environment", "competition", "neutral"). Default is "neutral".
#' @param whichRun Integer, specifying from which result the data should be collected (default: the first).
#' @return Vector, containing the trait values
#' @export
getSpeciesTrait <- function (sim, speciesID, trait="neutral", whichRun = 1) {
  if (.firstWarning("getSpeciesTrait")) .Deprecated("getSpeciesTraits", old = "getSpeciesTrait")
  col <- c(neutral = "neutralTrait", competition = "compTrait", environment = "envTrait")[trait]
  if (is.na(col)) stop("Trait must be 'neutral', 'competition' or 'environment'")
  getSpeciesTraits(sim, speciesID, which.result = whichRun)[[col]]
}

#' @title Traits of the Individuals of a Species
#' @description Extracts the traits of the individuals of a species from a result of a simulation.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}.
#' @param speciesID Integer, species ID
#' @param which.result Integer, the result (recorded generation) to use; by default (NULL), the last result.
#' @param sim,whichRun Deprecated names of \code{simu} and \code{which.result}.
#' @return A data frame with one row per individual of the species and the columns \code{envTrait}, \code{compTrait} and \code{neutralTrait}.
#' @seealso \code{\link{getAverageTraits}} for the mean traits of each species.
#' @family species and traits
#' @example inst/examples/utils-getSpeciesTraits-help.R
#' @export
getSpeciesTraits <- function (simu, speciesID, which.result = NULL, sim, whichRun) {
  simu <- renamedArg(simu, sim, missing(simu), missing(sim), "simu", "sim")
  which.result <- renamedArg(which.result, whichRun, missing(which.result), missing(whichRun), "which.result", "whichRun")
  which.result <- .whichResult(simu, which.result)
  o <- simu$Output[[which.result]]
  sel <- which(o$specMat == speciesID)
  data.frame(envTrait = o$traitMat[sel], compTrait = o$compMat[sel], neutralTrait = o$neutMat[sel])
}

# one selected result: NULL gives the last
.whichResult <- function(simu, which.result) {
  n <- .nResults(simu)
  if (is.null(which.result)) return(n)
  checkmate::assert_int(which.result, lower = 1, upper = n)
  as.integer(which.result)
}

# selected results: NULL gives the last, "all" all results (#212)
.whichResults <- function(simu, which.result) {
  n <- .nResults(simu)
  if (is.null(which.result)) return(n)
  if (identical(which.result, "all")) return(seq_len(n))
  checkmate::assert_integerish(which.result, lower = 1, upper = n, any.missing = FALSE, min.len = 1)
  as.integer(which.result)
}

# number of results of a simulation, with an error e.g. for an EcoPhyloSimList; simulations made by
# hand may have no class
.nResults <- function(simu) {
  if (!is.list(simu) || is.null(simu$Output)) .assertSimu(simu)
  length(simu$Output)
}

# error for functions that take one simulation
.assertSimu <- function(simu) {
  if (!.isSimu(simu)) stop("simu must be an EcoPhyloSim object; for several simulations, use lapply().", call. = FALSE)
}

# names of the selected results in $Output; without names (e.g. objects made by hand or before
# 0.3.3), as runSimulation() names the results
.resultNames <- function(simu, results) {
  if (is.null(names(simu$Output))) {
    paste0("gen", format(modelGenerations(simu$Model)[results], scientific = FALSE, trim = TRUE))
  } else {
    names(simu$Output)[results]
  }
}

# columns result (name in $Output) and generation, one row per selected result, to put first in the
# data frames of analysis functions, also for one result (section 2 of #212)
.resultId <- function(simu, results) {
  data.frame(result = .resultNames(simu, results), generation = modelGenerations(simu$Model)[results])
}

# applies fun to the selected results and binds the data frames, with the columns of .resultId() first
.perResult <- function(simu, results, fun) {
  .bindRows(lapply(results, function(i) fun(simu$Output[[i]])), id = .resultId(simu, results))
}

# Internal helper: removes extinct tips as ape::drop.fossil(), but with root-to-tip
# distances in linear time; drop.fossil() builds the matrix of all node distances,
# which crashes R on Windows above 23170 tips (fixes #168)
.dropFossil <- function(phy, tol = 1e-8) {
  if (!inherits(phy, "phylo")) # phylogeny is 0 for a single species and NULL for NeutralMod()
    stop("The result has no phylogeny: it contains only one species (see ?runSimulation) or comes from NeutralMod().",
         call. = FALSE)
  x <- ape::node.depth.edgelength(phy)[seq_len(ape::Ntip(phy))]
  ape::drop.tip(phy, which(x < max(x) - tol))
}

# Internal helper: cophenetic() of a tree; ape::dist.nodes() stores (Ntip + Nnode)^2 in a C
# long, which overflows on platforms with a 32-bit long (Windows) above 2^31 - 1 and crashes
# R, so it stops with an error of class "largeTree" instead (fixes #168)
.cophenetic <- function(phy, limit = if (.Machine$sizeof.long < 8) .Machine$integer.max else Inf) {
  if ((ape::Ntip(phy) + phy$Nnode)^2 > limit)
    stop(errorCondition(paste0("Phylogenetic distances are not available for trees of this size (more than ",
                               "23170 species in a binary tree) on this platform, because ape::dist.nodes() would crash R."),
                        class = "largeTree", call = NULL))
  stats::cophenetic(phy)
}

# Internal helper: gamma statistic of the extant species; ape::gammaStat() needs a
# binary tree, so polytomies are resolved deterministically (fixes #169)
.gammaStat <- function(phy) {
  ape::gammaStat(ape::multi2di(.dropFossil(phy), random = FALSE))
}



# binds a list of data frames (one per simulation); elements that are not data frames, e.g. of failed
# simulations, give a row of NA. If the data frames cannot be bound, the list is returned with a warning.
.bindRows <- function(lst, id = NULL) {
  ok <- vapply(lst, is.data.frame, logical(1))
  if (!any(ok)) return(NULL)
  empty <- lst[[which(ok)[1]]][1, , drop = FALSE]
  empty[] <- NA
  rows <- lapply(seq_along(lst), function(i) {
    r <- if (ok[i]) lst[[i]] else empty
    if (is.null(id)) r else cbind(id[i, , drop = FALSE][rep(1, max(1, nrow(r))), , drop = FALSE], r)
  })
  out <- tryCatch(do.call(rbind, rows), error = function(e) {
    warning("The results could not be combined into one data frame (", conditionMessage(e),
            "), so they are returned as a list.", call. = FALSE)
    NULL
  })
  if (is.null(out)) return(lst)
  rownames(out) <- NULL
  out
}

# Deprecation warnings are given once per session, as scripts call the same functions for many
# simulations; option EcoPhyloSim.warnOnce = FALSE gives them at every call (used in the tests)
.warned <- new.env()
.firstWarning <- function(key) {
  if (!isFALSE(getOption("EcoPhyloSim.warnOnce")) && isTRUE(.warned[[key]])) return(FALSE)
  .warned[[key]] <- TRUE
  TRUE
}
.warnOnce <- function(key, ...) if (.firstWarning(key)) warning(..., call. = FALSE)
