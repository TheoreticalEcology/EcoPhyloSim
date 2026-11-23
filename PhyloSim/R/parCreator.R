#' @title  Parameter Generator 
#' @description Function to create a list of parameters for biogeographical simulations with \code{\link{runSimulation}} or \code{\link{runSimulationBatch}}
#' @param x  Integer, Dimension of the model landscape in x-direction; the grid must have at least 2 cells (x * y >= 2)
#' @param y  Integer, Dimension of the model landscape in y-direction
#' @param dispersal Numeric or character. Type 0 or "global" for global dispersal. For local dispersal, a number >= 0.5 sets the dispersal distance; 2 * floor(2 * dispersal) + 1 must not exceed min(x, y). Only multiples of 0.5 have an effect (see \code{vignette("ModelDescription", package = "EcoPhyloSim")}).
#' @param generations Integer or vector of Integers, number of generations or sequence of generations the model runs over (formerly \code{runs}; see Details); values must not decrease.
#' @param specRate Numeric, speciation rate: mean number of speciation events per generation (the realized number is drawn from a Poisson distribution); must not exceed x * y
#' @param negativeDD Numeric between 0 and 1, strength of negative density dependence (formerly \code{density}); 0 (default) switches it off. Its fitness term is \code{1 - negativeDD * S}, where \code{S} is the similarity to the neighbors within \code{negativeDDCut} (see \code{negativeDDKernel}); with the "species" kernel, each of the \code{k} neighbors that is conspecific contributes \code{negativeDD / k}. With a function or values as \code{negativeDDResponse}, \code{negativeDD > 0} only switches it on.
#' @param environment Numeric, determining whether or how strong the environment influences the model.  By default (environment=0) there is no influence of the environment. The higher the value of the parameter, the stronger is the influence of the environment. Environment value must be between 0 and 1.
#' @param nicheWidth Numeric > 0, width (standard deviation) of the Gaussian environmental niche (no effect on the simulation if environment = 0). The default 0.03659906 is the value that was fixed in earlier versions. Values much smaller or larger than the spread of the environment (standard deviation about 0.29 for the default gradient) weaken environmental filtering; values below 0.003 or above 3 give a message.
#' @param fitnessActsOn Character vector, the life stages on which fitness acts: "mortality" (default; individuals with low fitness in their cell die more often), "reproduction" (parents with high fitness in their own cell produce more offspring), "recruitment" (the offspring of a parent is established in a free cell with a probability given by its fitness in that cell, evaluated with the traits of the parent), or a combination, e.g. \code{c("mortality", "recruitment")}; "both" is short for \code{c("mortality", "reproduction")}. With several stages, environment and density dependence act at each of them. With global dispersal, "reproduction" is only implemented if environment, negativeDD, positiveDD, redQueen and redQueenStrength are 0. redQueen and redQueenStrength do not act on recruitment. With "recruitment", the parents within dispersal range compete in a weighted lottery for the free cell, so there is no effect if they all have the same fitness there; parents are drawn until a recruit is accepted, and after as many rejections as there are possible parents (at most 1000), the parent is drawn directly with probabilities proportional to dispersal weight times fitness. With global dispersal and the environment, parents are proposed from bins of their environmental trait after 10 rejections, which gives the same probabilities with fewer rejections.
#' @param fitnessBaseMortalityRatio Integer >= 1, ratio of the death rates at fitness terms 0 and 1 for each mechanism acting on mortality (environment, negative and positive density dependence; see Details). For a linear term with strength \code{s} (e.g. \code{negativeDD}), the ratio between individuals is at most \code{1 + (fitnessBaseMortalityRatio - 1) * s}. 1 gives no fitness differences in mortality. No effect if fitness does not act on mortality.
#' @param negativeDDCut Integer >= 1, radius of the neighborhood for negative density dependence (formerly \code{densityCut}; no effect if negativeDD = 0); must not exceed min(x, y), and 2 * negativeDDCut + 1 must not exceed min(x, y) if negativeDD > 0. The neighborhood contains the cells with \code{dx^2 + dy^2 <= negativeDDCut^2} except the focal cell (on a torus): 4, 12 and 28 cells for 1, 2 and 3.
#' @param fission Integer, determining which fission type should be used. Options are 0 (none = default), 1 (every second individual of the species, in grid order, becomes part of the new species) and 2 (the species is split geographically into two halves along the axis on which it extends farther, measured on the torus; one becomes the new species). Halves are rounded up, so that a species with one individual is replaced as a whole. Without protracted speciation, each event creates one new species, also if the species was split before in the same generation. With \code{protracted > 0}, an event splits only the individuals not marked by an earlier event, or, if it hits a marked individual, the individuals marked together with it.
#' @param protracted Integer >= 0. With \code{protracted > 0}, the individual chosen for speciation becomes a new species only if it survives \code{protracted} generations; its offspring do not inherit this incipient state, so speciation becomes much rarer with larger values, and \code{specRate} counts incipient individuals. Default is 0.
#' @param redQueenStrength Numeric, determining the strength of the Red Queen effect. A value > 0 means a new species gets a fitness boost due to its novelty. Must not be negative.
#' @param redQueen Numeric, determining the strength of the fitness decline of an aging species. Must not be negative.
#' @param airmat matrix determining the environment of the simulation, with `y` rows and `x` columns (the grid dimensions); values must be between 0 and 1. A single value (the default) gives an environmental gradient along `x` that rises from 0 to 1 and falls back (1 - |2i/x - 1| in column i = 0, ..., x - 1, so the maximum is below 1 if x is odd).
#' @param seed Integer, the seed of R's random number generator for the simulation (see \code{\link{runSimulation}}). If NULL (default), a seed is drawn from R's random number stream, so that \code{set.seed()} before \code{createCompletePar()} also gives reproducible results. Results for a seed are reproducible on the same platform with the same compiler settings; on other platforms, trait values can differ in the last digits (compilers may fuse multiplications and additions), which could in principle change the course of a simulation.
#' @param type Character, determining which model should be used. Currently only "base" (the default) is available. For a simple neutral model in R, see \code{\link{NeutralMod}}.
#' @param scenario String, further information you want to add to the parameter set in order to refer to a model run more conveniently. 
#' @param calculateSummaries Logical, determining whether summary statistics should be calculated
#' @param convertToBinaryTree Logical, determining if the phylogeny should be converted into a binary tree
#' @param negativeDDKernel Character, how the similarity \code{S} of an individual to its neighbors is measured for negative density dependence: "absolute" (default) uses the absolute difference in the competition trait, \code{S = 1 - D}, where \code{D} is the mean difference to the neighbors; "gaussian" uses the mean of \code{exp(-0.5 * (difference / negativeDDWidth)^2)} over the neighbors; "species" uses the proportion of conspecifics among the neighbors, i.e., conspecific density dependence that acts from the first speciation on. The trait-based kernels act only once the competition traits have diverged, which takes thousands of generations, because all individuals start with the same traits; a large enough jump of the competition trait at speciation (e.g. \code{speciationTraitJump = c(0, 0.3, 0)}) makes the absolute kernel act within a few hundred generations. Strengths are not directly comparable between kernels, as the distributions of \code{S} differ.
#' @param negativeDDWidth Numeric > 0, width of the Gaussian kernel for \code{negativeDDKernel = "gaussian"}; values above 1 give a message, as the competition trait lies between 0 and 1, and so do values below 0.001, as the trait differs by about 0.01 within species.
#' @param negativeDDResponse Experimental. "linear" (default) for the fitness term \code{1 - negativeDD * S}, or a function of the similarity \code{S} between 0 and 1 that returns the fitness term (between 0 and 1), e.g. \code{function(S) exp(-a * k * S)} with \code{negativeDDKernel = "species"} and \code{k} neighbors (see \code{negativeDDCut}), which multiplies the probability of establishment (\code{fitnessActsOn = "recruitment"}) or the number of offspring ("reproduction") by \code{exp(-a)} per conspecific neighbor. A function is stored as its values at equally spaced \code{S} from 0 to 1: at each number of conspecifics with \code{negativeDDKernel = "species"}, otherwise at 1001 values. Such a vector of at least 2 values can also be given directly; between its values, the term is interpolated linearly. The values are not recomputed if \code{negativeDDCut} or \code{negativeDDKernel} is changed in the list afterwards.
#' @param positiveDD Experimental. Numeric between 0 and 1, strength of positive density dependence (e.g. facilitation by mutualists): individuals with dissimilar neighbors within \code{positiveDDCut} are disadvantaged, with the fitness term \code{1 - positiveDD * (1 - S)}. As the grid is always full, this is the same as an advantage of individuals with similar neighbors. By default (0) there is none. Positive density dependence is destabilizing: on its own and with otherwise default settings, already \code{positiveDD = 0.1} left two or three species after 1000 generations (neutral: about eight), and with \code{dispersal = 1} and \code{specRate = 2}, \code{positiveDD = 0.02} led to the dominance of one species (mean Shannon index 0.09 over 5 runs after 5000 generations; neutral: 2.1), so it is meant to be combined with negative density dependence at another radius or specificity. With the "species" kernel and \code{fission = 0}, a new species starts as a single individual without conspecific neighbors and therefore gets the full penalty \code{positiveDD}.
#' @param positiveDDCut,positiveDDKernel,positiveDDWidth Radius, similarity measure (default "species") and Gaussian width for positive density dependence, as \code{negativeDDCut}, \code{negativeDDKernel} and \code{negativeDDWidth}.
#' @param speciationTraitJump Numeric, one value for all traits or three values (environment, competition and neutral trait), each between 0 and 1: half-width \code{w} of a trait jump at speciation. Each trait of a new species changes by a value drawn uniformly from \code{(-w, w)} and is reflected at 0 and 1; with fission, all individuals of the new species share the jump, and with protracted speciation, it happens when speciation completes. With the default 0, new species keep the traits of their founding individual and diverge only slowly (see \code{negativeDDKernel}); with 1, the traits of a new species are uniform between 0 and 1, independent of its ancestor, so that they lose their phylogenetic signal.
#' @param density,densityCut,runs Deprecated names of \code{negativeDD}, \code{negativeDDCut} and \code{generations}.
#' @param prunePhylogeny Logical, whether extinct lineages without living descendants are removed from the phylogeny during the run, which keeps the tree and memory use small; the phylogeny then contains only the extant species (see \code{\link{runSimulation}}). If FALSE, all species are kept.
#' @details Fitness: environment and density dependence give fitness terms between 0 and 1, \code{w_env = environment * exp(-0.5 * ((E - t) / nicheWidth)^2) + 1 - environment} and the terms of negative and positive density dependence (see \code{negativeDD} and \code{positiveDD}). If several act on mortality, their relative death rates multiply (proportional hazards, i.e. their effects add up on the logarithmic scale of the death rate): an individual dies at a rate proportional to the product of \code{1 + (m - 1) * (1 - w)} over these terms, with \code{m = fitnessBaseMortalityRatio}. As the number of deaths per generation is fixed (\code{x * y}), only relative rates matter, and a term that is equal for all individuals has no effect. For reproduction and recruitment, the terms multiply directly. The Red Queen bonus multiplies fitness by \code{1 + redQueenStrength * exp(-redQueen * age)} (age of the species in generations); with several mechanisms on mortality, it divides the death rate by this factor.
#'
#' If generations is a sequence of generations, intermediate results are saved. E.g. when generations is c(500, 600, 700), the simulation runs 700 generations in total, and the intermediate results at generations 500 and 600 are saved additionally. The intermediate and end results are saved in the output of \code{runSimulation}.
#' @return A List with parameters
#' @seealso \code{\link{getMortalityData}} for analyses of density dependence in mortality
#' @example /inst/examples/parCreator-help.R
#' @export

createCompletePar <- function(x = 50, y = 50, dispersal = "global", generations = 100, specRate = 1.0, negativeDD = 0, environment = 0, nicheWidth = 0.03659906, fitnessActsOn = "mortality" , fitnessBaseMortalityRatio = 10, negativeDDCut = 1, seed=NULL,  type = "base", fission = 0, redQueen = 0, redQueenStrength = 0, protracted = 0, airmat = 1, scenario = NULL, calculateSummaries = FALSE, convertToBinaryTree = TRUE, prunePhylogeny = TRUE, negativeDDKernel = "absolute", negativeDDWidth = 0.1, negativeDDResponse = "linear", positiveDD = 0, positiveDDCut = 1, positiveDDKernel = "species", positiveDDWidth = 0.1, speciationTraitJump = 0, density, densityCut, runs){

  # old names, before negative and positive density dependence were separated
  negativeDD <- renamedArg(negativeDD, density, missing(negativeDD), missing(density), "negativeDD", "density")
  negativeDDCut <- renamedArg(negativeDDCut, densityCut, missing(negativeDDCut), missing(densityCut),
                              "negativeDDCut", "densityCut")
  generations <- renamedArg(generations, runs, missing(generations), missing(runs), "generations", "runs")
    
  soilmat <- 1 # Needs to be defined here as long as it is not
               # implemented in the model
  if (length(airmat) != 1) checkmate::assert_matrix(airmat, nrows = y, ncols = x)

  if(length(soilmat) != 1){
    if((nrow(soilmat) != y) | (ncol(soilmat)!= x)) stop("Environment and matrix size do not match")
  }

  airmat <- as.numeric(airmat)
  
  # The soilmat is not implemented in the model so far.
  soilmat = 1
  soilmat <- as.numeric(soilmat)
  
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1)
  
  par = list(x=x,y=y,dispersal = dispersal, generations = generations, specRate = specRate, 
             negativeDD = negativeDD, environment = environment, nicheWidth = nicheWidth, fitnessActsOn=fitnessActsOn,
             fitnessBaseMortalityRatio=fitnessBaseMortalityRatio, negativeDDCut = negativeDDCut, 
             seed = seed, type = type, scenario = scenario, fission = fission, 
             redQueen = redQueen, redQueenStrength = redQueenStrength, protracted = protracted,
             airmatR = airmat, soilmatR=soilmat, calculateSummaries=calculateSummaries,
             convertToBinaryTree = convertToBinaryTree, prunePhylogeny = prunePhylogeny,
             negativeDDKernel = negativeDDKernel, negativeDDWidth = negativeDDWidth,
             negativeDDResponse = negativeDDResponse, positiveDD = positiveDD, positiveDDCut = positiveDDCut,
             positiveDDKernel = positiveDDKernel, positiveDDWidth = positiveDDWidth,
             speciationTraitJump = speciationTraitJump)
  
  par <- checkPar(par)

  return(par)
  
}

