#' @title Run Several Simulations, Optionally in Parallel
#' @description Runs \code{\link{runSimulation}} for each of a list of parameter sets, sequentially or in parallel on several cores, e.g. to compare scenarios or to run replicates.
#' @param pars A list of parameter sets as created by \code{\link{createCompletePar}} 
#' @param parallel FALSE (default) for sequential runs, or an integer giving the number of cores used for parallel computing. If parallel = TRUE or "auto", n-1 cores are used.
#' @param backup Logical, determining whether the results of the individual scenario runs should be saved with saveRDS() as \emph{scenario}.rds in the working directory (advised if the simulation takes a long time, or if the individual scenarios vary greatly in runtime. Default is FALSE)
#' @param strip NULL, "summaries" or a function. With "summaries", only the summary statistics stored by \code{\link{runSimulation}} with \code{calculateSummaries} in \code{createCompletePar()} are returned (from the last result); with a function, its value for each simulation, computed where the simulation runs, so that only this value is kept in memory.
#' @param progress Logical, if TRUE (default), reports the start and the total runtime as messages and, for sequential runs in interactive sessions (not while knitting a document), shows a progress bar over the simulations.
#' @param onError "stop" (default) to stop with an error if a simulation fails (sequential runs finish the remaining simulations first), or "NA" to return NA for each failed simulation, with the error message as attribute "error" and a warning that lists the failed simulations.
#' @return An object of class \code{\link{EcoPhyloSimList}}; with \code{strip = "summaries"}, a data frame with one row per simulation and the columns \code{simulation} (its position in \code{pars}), \code{result}, \code{generation} and the statistics (NA for a simulation that failed); with a function as \code{strip}, a plain list with one element per simulation.
#' @details This function uses the \pkg{foreach} and \pkg{doParallel} packages to run the simulations in parallel on several cores. If the parameter sets have a \code{scenario} (see \code{\link{createCompletePar}}), the elements of the result are named after it. \cr\cr For a reference table of parameters and summary statistics, e.g. for approximate Bayesian computation, see \code{\link{simulateReferenceTable}}. \cr\cr The phylogeny is passed to R in the newick format and parsed to an object of class "phylo" with the function \code{\link[ape]{read.tree}} from the \pkg{ape} package.
#' @family simulation
#' @example /inst/examples/runSimulationBatch-help.R
#' @importFrom foreach foreach %dopar% %do%
#' @export
#' 
runSimulationBatch <- function(pars, parallel = FALSE, backup = FALSE, strip = NULL, onError = c("stop", "NA"), progress = TRUE){
  #start timing
  ptm <- proc.time() 
  onError <- match.arg(onError)
  checkmate::assert_flag(progress)
  say <- function(...) if (progress) message(...)
  errorHandling <- if (onError == "NA") "pass" else "stop" # fixes #158
  if (!is.null(strip) && !identical(strip, "summaries") && !is.function(strip)) stop("EcoPhyloSim::runSimulationBatch unrecognized argument to strip")
  stripFun <- if (identical(strip, "summaries")) function(simu) simu$Output[[length(simu$Output)]]$summaries else strip
  
  if (parallel != FALSE){
    say("running ", length(pars), " batch simulations with parallelization")
    
    if (parallel == TRUE | parallel == "auto") cores <- parallel::detectCores() - 1
    if (is.numeric(parallel)) cores <- parallel
    cl <- startCluster(cores)
    
    out <- foreach(i=1:length(pars), .packages = c("EcoPhyloSim"), .errorhandling = errorHandling) %dopar%{
      
      OUT <- runSimulation(pars[[i]])
      
      if(backup == TRUE){
        name <- paste0(pars[[i]]$scenario, ".rds")
        saveRDS(OUT, file = name)
      }
      
      if (!is.null(stripFun) && !is.null(OUT)) OUT <- stripFun(OUT)
      OUT
    }
    parallel::stopCluster(cl)
  } else {
    say("running ", length(pars), " batch simulations without parallelization")
    bar <- progress && interactive() && !isTRUE(getOption("knitr.in.progress"))
    if (bar) {
      pb <- utils::txtProgressBar(max = length(pars), style = 3)
      on.exit(if (bar) close(pb), add = TRUE) # also after an error or interrupt
    }
    out <- foreach(i=1:length(pars), .packages = c("EcoPhyloSim"), .errorhandling = errorHandling) %do%{
      if (bar) utils::setTxtProgressBar(pb, i - 1) # simulations finished, also failed ones
      OUT <- runSimulation(pars[[i]], progress = FALSE)
      
      if(backup == TRUE){

        name <- paste0(pars[[i]]$scenario, ".rds")
        saveRDS(OUT, file = name)
      }
      if (!is.null(stripFun) && !is.null(OUT)) OUT <- stripFun(OUT)
      OUT
    }
    if (bar) {
      utils::setTxtProgressBar(pb, length(pars))
      close(pb)
      bar <- FALSE
    }
  }
  
  # Fix the naming assignment
  for (i in 1:length(pars)) names(out)[i] <- pars[[i]]$scenario
  
  failed <- which(vapply(out, inherits, logical(1), what = "error"))
  if (length(failed) > 0) {
    warning(length(failed), " of ", length(out), " simulations failed and are NA: ",
            paste0(failed, " (", vapply(out[failed], conditionMessage, ""), ")", collapse = "; "), call. = FALSE)
    out[failed] <- lapply(out[failed], function(e) structure(NA, error = conditionMessage(e)))
  }
  
  if(is.null(strip)) {
    class(out) <- c("EcoPhyloSimList", "PhylosimList")
  } else {
    class(out) <- "list"
  }
  if (identical(strip, "summaries")) {
    bound <- .bindRows(out, id = data.frame(simulation = seq_along(out)))
    if (is.null(bound)) warning("No simulation has summary statistics; set calculateSummaries in createCompletePar().", call. = FALSE)
    else out <- bound
  }
  
  # Fix timing output
  time <- proc.time() - ptm
  say("Finished after ", floor(time[3]/60), " minute(s) and ", round(time[3]%%60, 2), " second(s).")
  
  return(out)
}

# starts a PSOCK cluster whose workers use the library paths of the session (#120) and registers it for foreach.
# The paths are passed as a call, not as a package function, which the worker could only
# unserialize after loading EcoPhyloSim from its default library (fixes #190)
startCluster <- function(nCores) {
  cl <- parallel::makeCluster(nCores)
  parallel::clusterCall(cl, eval, call(".libPaths", .libPaths()))
  doParallel::registerDoParallel(cl)
  return(cl)
}
