#' @title Simulate Community Assembly
#' @description Runs the model of species community assembly with the parameters created by \code{\link{createCompletePar}}: speciation, dispersal, environmental filtering and density dependence on a grid of cells, each occupied by one individual.
#' @param par a list of model parameters created with \code{\link{createCompletePar}}
#' @param progress logical, whether to show a progress bar with the estimated remaining time in interactive sessions (not while knitting a document). The estimate assumes a constant time per generation and is too short if later generations take longer, e.g. while the number of species grows. In either case, the run can be interrupted (e.g., with Esc or Ctrl+C), and a time limit set with \code{\link{setTimeLimit}} stops it with an error.
#' @return An object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}: a list with the parameters (\code{Model}) and, for each recorded generation, the matrices of the species, the environment, the three traits and the birth generations of the individuals, and the phylogeny (\code{Output}).
#' @details If \code{generations} in \code{\link{createCompletePar}} has more than one element, e.g. \code{c(1000, 2000)}, the result at each of these generations is saved in \code{Output}; most analysis and plot functions select one with their argument \code{which.result}. \cr\cr To run several parameter sets, optionally in parallel, use \code{\link{runSimulationBatch}}. \cr\cr It is possible that more than one new species arises per generation. This leads to a multifurcated phylogeny, yet many packages such as "ape" can only work with bifurcating trees. If `convertToBinaryTree = TRUE` (the default), the phylogeny is converted to a bifurcating one using `multi2di(random = FALSE)` from the "ape" package, so that the same `seed` gives the same phylogeny. \cr\cr Branch lengths of the phylogeny are in generations. Speciation and extinction events of generation g are placed at time g (with \code{protracted > 0}, a new species splits off at the generation in which its speciation started), and the census of generation g (an entry in \code{generations}) at time g + 0.5, after all events of that generation. Tips of extant species therefore end half a generation after those of species that went extinct in the last generation, so that \code{ape::drop.fossil()} removes the latter. Internal nodes are labeled with the species from which the descendants emerged (nodes added by \code{convertToBinaryTree} have no label); the tree has no root edge. With \code{prunePhylogeny = TRUE} (the default), the phylogeny contains only the extant species; with \code{prunePhylogeny = FALSE}, it also contains all extinct species as tips. \cr\cr If a result contains only one species, no phylogeny can be built, and its `phylogeny` element is set to 0 with a warning. This is common in short runs, because all individuals start as one species and new species arise at a rate of `specRate` per generation. \cr\cr The simulation uses R's random number generator, set with \code{set.seed(par$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")}; the random number state of the R session is restored afterwards. Results for a given seed therefore do not depend on the compiler's random number library.
#' @family simulation
#' @import Rcpp
#' @useDynLib EcoPhyloSim, .registration = TRUE
#' @export
#' @example /inst/examples/runSimulation-help.R


runSimulation <- function(par, progress = TRUE)
{
  par <- checkPar(par)
  checkmate::assert_flag(progress)
  localSeed(par$seed) # seeds R's random number generator for this call and restores it afterwards (#135)
  
  # GENERAL SETTINGS
  
  if (par$type == "base"){
    
    if (par$dispersal == "global" | par$dispersal == 0){
      dispersal = 1
      dispersalCut = 1
    }else if (is.numeric(par$dispersal)){
      dispersalCut = 2*par$dispersal
      dispersal = 3
    }else stop("wrong dispersal parameter") 
    
    actsOn <- fitnessStages(par$fitnessActsOn)
    mortalityFitness <- "mortality" %in% actsOn
    reproductiveFitness <- "reproduction" %in% actsOn

    kernels <- c("absolute", "gaussian", "species")
    # user-defined density response, stored by checkPar() as values over the similarity S in [0, 1]
    densityTable <- if (is.numeric(par$negativeDDResponse)) par$negativeDDResponse else numeric(0)
    
    # negativeDD and environment stay numeric, so that the stored $Model passes checkPar() when rerun (#118)
    par$compStrength <- if (par$negativeDD == 0) 1 else par$negativeDD
    par$envStrength <- if (par$environment == 0) 1 else par$environment
    neutral <- par$negativeDD == 0 && par$positiveDD == 0 && par$environment == 0
    
    # value during the burn-in: the target value unless given in par$burnIn
    burnInValue <- function(n) if (is.null(par$burnIn[[n]])) par[[n]] else par$burnIn[[n]]

    ptm <- proc.time()
    
    out <- callModel( x = par$x, 
                      y = par$y, 
                      dispersal = dispersal, 
                      runs = round(par$generations), 
                      specRate = par$specRate, 
                      dens = par$negativeDD > 0, 
                      env = par$environment > 0, 
                      neutral = neutral, 
                      mort = mortalityFitness, 
                      mortStrength = par$fitnessBaseMortalityRatio, 
                      repro = reproductiveFitness, 
                      dispersalCutoff = dispersalCut, 
                      densityCutoff = par$negativeDDCut, 
                      envStrength = par$envStrength, 
                      compStrength = par$compStrength, 
                      fission = par$fission, 
                      redQueen = par$redQueen, 
                      redQueenStrength = par$redQueenStrength, 
                      protracted = par$protracted, 
                      airmatR = as.numeric(par[["envLayers"]]),
                      prunePhylogeny = par$prunePhylogeny,
                      nicheWidth = par$nicheWidth,
                      recruit = "recruitment" %in% actsOn,
                      densityKernel = match(par$negativeDDKernel, kernels),
                      densityWidth = par$negativeDDWidth,
                      densityTable = densityTable,
                      positiveStrength = par$positiveDD,
                      positiveCutoff = par$positiveDDCut,
                      positiveKernel = match(par$positiveDDKernel, kernels),
                      positiveWidth = par$positiveDDWidth,
                      traitSpeciationJump = rep_len(par$traitSpeciationJump, 3),
                      traitEvolution = rep_len(par$traitEvolution, 3),
                      traitPull = rep_len(par$traitPull, 3),
                      burnIn = if (is.null(par$burnIn)) 0L else as.integer(par$burnIn$generations),
                      burnInTraitSpeciationJump = rep_len(burnInValue("traitSpeciationJump"), 3),
                      burnInTraitEvolution = rep_len(burnInValue("traitEvolution"), 3),
                      burnInTraitPull = rep_len(burnInValue("traitPull"), 3),
                      progress = progress && interactive() && !isTRUE(getOption("knitr.in.progress")))
    
    runtime <- as.numeric((proc.time() - ptm)[3])

    # The following code reshuffles the output to the structure 
    # of a phylosim class
    output<-list()
    for (i in 1:length(par$generations)){
      
      specMati = matrix(out[[i]]$Species,ncol=par$x, nrow=par$y)
      if(length(unique(c(specMati)))==1){
        phyloi <- 0
        warning("Only one species in the community at generation ", par$generations[i], "; phylogeny set to 0. Increase generations or specRate.")
      }else{
        phyloi <- ape::read.tree(text= out[[i]]$Phylogeny)
      }
       
      output$Output[[i]] = list(
        specMat = matrix(out[[i]]$Species,ncol=par$x, nrow=par$y), 
        traitMat= matrix(out[[i]]$EnvTrait,ncol=par$x, nrow=par$y), 
        envMat = matrix(out[[i]]$Environment,ncol=par$x, nrow=par$y), 
        compMat = matrix(out[[i]]$CompetitionTrait,ncol=par$x, nrow=par$y), 
        neutMat = matrix(out[[i]]$NeutralTrait,ncol=par$x, nrow=par$y),
        birthMat = matrix(out[[i]]$BirthGeneration, ncol = par$x, nrow = par$y),
        phylogeny = if (par$convertToBinaryTree && !is.double(phyloi)) ape::multi2di(phyloi, random = FALSE) else phyloi, 
        phyloTXT = out[[i]]$Phylogeny,
        summaries = NA)
    }
    names(output$Output) <- paste0("gen", format(par$generations, scientific = FALSE, trim = TRUE))
    par$runtime <- runtime
    
    output$Model <- par
    
    class(output) <- c("EcoPhyloSim", "PhyloSim")
    
    if (!isFALSE(par$calculateSummaries)) { # stored with the result they describe (#212)
      stats <- if (isTRUE(par$calculateSummaries)) "descriptive" else par$calculateSummaries
      output$Output[[length(output$Output)]]$summaries <- calculateSummaryStatistics(output, statistics = stats)
    }
    
    return(output)
    
  }else stop("unknown model type: ", par$type, "; for a neutral model in R, use NeutralMod()")
}
