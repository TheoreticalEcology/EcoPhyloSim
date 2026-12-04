#' @title Get Recent Species
#' @description Function to extract the recent species of an EcoPhyloSim object
#' @param sim EcoPhyloSim object
#' @details The function extracts the IDs of the recent species of the grid in the EcoPhyloSim object.
#' @return List of vectors containing the species IDs.
#' @author Tankred Ott
#' @examples 
#' ## Define a parameter set
#' par <- createCompletePar(x = 50, y = 50, dispersal = "global", generations = c(500,1000),
#'         negativeDD = 1, environment = 0.5, specRate = 1)
#'
#' ## Run the model
#' simu <- runSimulation(par)
#' 
#' ## Extract species IDs
#' speciesIDs <- getSpecies(simu)
#' 
#' @export
getSpecies <- function (sim) {
  nRuns <- length(sim$Output)
  
  out <- list(rep(NA, nRuns))
  for (i in 1:nRuns) {
    out[[i]] <- unique(as.vector(sim$Output[[i]]$specMat))
  }
  return(out)
}

#' @title Get Species Trait
#' @description Function to extract the traits of a species from an EcoPhyloSim object.
#' @param sim EcoPhyloSim object
#' @param speciesID Integer, species ID
#' @param trait String, determining which trait should be returned ("environment", "competition", "neutral"). Default is "neutral".
#' @param whichRun Integer, specifying from which run the data should be collected.
#' @details The function extracts the environmental, competition or neutral trait of the species with speciesID from the EcoPhyloSim object. If there are multiple runs, whichRun determines which run should be used.

#' @return Vector, containing the trait values
#' @author Tankred Ott
#' @examples 
#' ## Define a parameter set
#' par <- createCompletePar(x = 50, y = 50, generations = c(500,1000),
#'         negativeDD = 1, environment = 0.5, specRate = 1)
#'
#' ## Run the model
#' simu <- runSimulation(par)
#' 
#' ## Extract species IDs
#' speciesIDs <- getSpecies(simu)
#' 
#' ## Get Species Traits of a species
#' envTraits <- getSpeciesTrait(simu, speciesIDs[[1]][1], "environment", 1)
#' 
#' hist(envTraits)
#' 
#' @export
getSpeciesTrait <- function (sim, speciesID, trait="neutral", whichRun = 1) {
  out <- NA
  specIndices <- getSpeciesIndices(sim, speciesID, whichRun)
  
  if (trait == "neutral") {
    out <- sim$Output[[whichRun]]$neutMat[specIndices]
  } else if (trait == "competition") {
    out <- sim$Output[[whichRun]]$compMat[specIndices]
  } else if (trait == "environment") {
    out <- sim$Output[[whichRun]]$traitMat[specIndices]
  } else {
    stop("Trait must be 'neutral', 'competition' or 'environment'")
  }
  
  return(out)
}

#' @title Get Species Traits
#' @description Function to extract the traits of a species from an EcoPhyloSim object.
#' @param sim EcoPhyloSim object
#' @param speciesID Integer, species ID
#' @param whichRun Integer, specifying from which run the data should be collected.
#' @details The function extracts the environmental, competition and neutral trait of the species with speciesID from the EcoPhyloSim object. If there are multiple runs, whichRun determines which run should be used.
#' @return List of trait types containing vectors with trait values.
#' @author Tankred Ott
#' @examples 
#' ## Define a parameter set
#' par <- createCompletePar(x = 50, y = 50, generations = c(500,1000),
#'         negativeDD = 1, environment = 0.5, specRate = 1)
#'
#' ## Run the model
#' simu <- runSimulation(par)
#' 
#' ## Extract species IDs
#' speciesIDs <- getSpecies(simu)
#' 
#' ## Get Species Traits of a species
#' traits <- getSpeciesTraits(simu, speciesIDs[[1]][1])
#' 
#' #hist(traits$environment)
#' 
#' @export
getSpeciesTraits <- function (sim, speciesID, whichRun = 1) {
  
  out <- list(environment=NA, competition=NA, neutral=NA)
  
  specIndices <- getSpeciesIndices(sim, speciesID, whichRun)
  
  out$environment <- getSpeciesTrait(sim, speciesID, "environment", whichRun)
  out$competition <- getSpeciesTrait(sim, speciesID, "competition", whichRun)
  out$neutral <- getSpeciesTrait(sim, speciesID, "neutral", whichRun)

  return(out)
}


#' @title Get Species Indices
#' @description Function to get the indices (positions) of a species on the grid of an EcoPhyloSim object
#' @param sim EcoPhyloSim object
#' @param speciesID Integer, species ID
#' @param whichRun Integer, specifying from which run the data should be collected.
#' @details The function returns the positions of all individuals of the species with speciesID in the species matrix of the run selected by whichRun.
#' @return Vector of indices
#' @author Tankred Ott
#' @keywords internal
getSpeciesIndices <- function (sim, speciesID, whichRun=1) {
  return(which(sim$Output[[whichRun]]$specMat == speciesID))  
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


