#' @title Mean Traits of Each Species
#' @description Calculates the mean of each trait over the individuals of each species, and the mean environment of the cells they occupy.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, or one of its results (an element of \code{simu$Output}). It needs the species matrix (\code{specMat}), the environment matrix (\code{envMat}) and the three trait matrices (\code{traitMat}, \code{compMat}, \code{neutMat}); with \code{orderPhylo = TRUE}, also the phylogeny (\code{phylogeny}).
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used.
#' @param orderPhylo Logical, determines whether species in the output are ordered according to the tips of the phylogeny (useful for aligning trait values with a phylogeny plot), rather than in the order returned by the species matrix. Default is TRUE.
#' @return A data frame with one row per species: \code{result} (the name of the result in \code{simu$Output}, e.g. "gen1000") and \code{generation}, both NA if \code{simu} is an element of \code{simu$Output}, which contains neither; \code{species}, the mean environment of the cells of the species (\code{env}) and the means of its traits (\code{envTrait}, \code{compTrait}, \code{neutralTrait}); the row names are the species IDs.
#' @seealso \code{\link{getSpeciesTraits}} for the traits of the individuals of one species.
#' @family species and traits
#' @example inst/examples/traitsGetter-help.R
#' @export

getAverageTraits <- function(simu,which.result =NULL,orderPhylo = TRUE){
  
  id <- data.frame(result = NA_character_, generation = NA_real_)
  if (!is.list(simu) || is.null(simu$specMat)) { # a single result is also accepted
    which.result <- .whichResult(simu, which.result)
    id <- .resultId(simu, which.result)
    simu <- simu$Output[[which.result]]
  }
  if (is.null(simu$traitMat)) stop("The result has no traits, e.g. because it comes from NeutralMod().", call. = FALSE)
  
  if(orderPhylo == TRUE){
    extantPhylogeny <- .dropFossil(simu$phylogeny)
    species =  as.numeric(sapply(list(extantPhylogeny$tip.label), substring, 2))    
  }else{
    species = unique(as.vector(simu$specMat))
  }
  
  means <- function(mat) vapply(species, function(sp) mean(mat[simu$specMat == sp]), numeric(1))
  data.frame(id, species = species, env = means(simu$envMat), envTrait = means(simu$traitMat),
             compTrait = means(simu$compMat), neutralTrait = means(simu$neutMat), row.names = species)
}


