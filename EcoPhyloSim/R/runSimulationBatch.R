#' @title Run Several Simulations, Optionally in Parallel
#' @description Runs \code{\link{runSimulation}} for each of several parameter sets, sequentially or in parallel on several cores, e.g. to compare scenarios, to run replicates, or to create a table of parameters and summary statistics, such as a reference table for approximate Bayesian computation (packages abc or abcrf) or training data for simulation-based inference.
#' @param pars a list of parameter sets created by \code{\link{createCompletePar}}, or a data frame with one row per simulation, whose columns are arguments of \code{\link{createCompletePar}}, e.g. values drawn from a prior.
#' @param fixed list of further arguments of \code{\link{createCompletePar}}, the same for all simulations; only if \code{pars} is a data frame.
#' @param statistics \code{NULL} (default) to return the simulations, or the statistics of each simulation: a value of the argument \code{statistics} of \code{\link{calculateSummaryStatistics}} (e.g. "descriptive"), or a function of a simulation that returns a named numeric vector or a data frame with the same columns for all simulations, e.g. \code{function(simu) c(richness = specRich(simu))} (outputs with several values, e.g. abundances, as a list column made with \code{I()}). Its names must differ from those of the other columns of the table (see Value).
#' @param which.result the results used by \code{\link{calculateSummaryStatistics}} if \code{statistics} names statistics (ignored otherwise); with several results, the table has one row per result.
#' @param keepSimulations logical; with \code{statistics}, if TRUE, also returns the simulations, otherwise (default) each simulation is discarded after its statistics are computed. Ignored without \code{statistics}.
#' @param saveSimulations \code{NULL} (default), or the path of a folder (created if needed) in which each simulation is saved with \code{saveRDS()} as \emph{sim_i}.rds, where i is its position in \code{pars}, e.g. for long runs (with \code{onError = "NA"}, so that the other results are also returned if a simulation fails). The function stops before the first simulation if one of these files already exists.
#' @param parallel FALSE (default) for sequential runs, or an integer giving the number of cores used for parallel computing. If parallel = TRUE or "auto", n-1 cores are used (at least one).
#' @param onError "stop" (default) to stop with an error if a simulation fails (after the remaining simulations have finished), or "NA" to keep going, with a warning that lists the failed simulations: without \code{statistics}, a failed simulation is NA with the error message as attribute "error"; with \code{statistics}, its row has the error message in the column \code{error} and NA statistics. Errors in \code{statistics} count as failures of the simulation.
#' @param progress Logical, if TRUE (default), reports the start and the total runtime as messages and, for sequential runs in interactive sessions (not while knitting a document), shows a progress bar over the simulations.
#' @return Without \code{statistics}, an object of class \code{\link{EcoPhyloSimList}}. With \code{statistics}, a data frame with one row per simulation (with \code{which.result}, or a function that returns a data frame, one row per row of its statistics) and the columns of \code{pars} (for a list, \code{simulation}, the position in \code{pars}), \code{scenario} (if the parameter sets have one), the \code{seed} of each simulation, \code{error} (NA, or the error message of a simulation that failed), \code{file} (with \code{saveSimulations}; NA if the simulation failed before it could be saved, while a simulation whose statistics failed is saved) and the statistics, which for named statistics start with the columns \code{result} and \code{generation}. If all simulations fail, the names returned by a function are not known, so their columns are missing. If the statistics of the simulations cannot be combined into one data frame, a list with a warning. With \code{keepSimulations = TRUE}, a list with the elements \code{table} and \code{simulations}.
#' @details This function uses the \pkg{foreach} and \pkg{doParallel} packages to run the simulations in parallel on several cores; a parallel run replaces a registered \pkg{foreach} backend by the sequential one. If the parameter sets have a \code{scenario} (see \code{\link{createCompletePar}}), the simulations are named after it. \cr\cr All parameter sets and the names of statistics are checked before the first simulation runs, so that invalid values stop the function at once. If \code{pars} is a data frame without a column \code{seed}, the seeds are drawn from R's random number generator, so that \code{set.seed()} before the call makes the results reproducible, also with \code{parallel} (with a list, \code{createCompletePar()} has already drawn them); each simulation can be rerun with \code{runSimulation(createCompletePar(...))} and its seed. \cr\cr The statistics are computed where the simulation runs, with R's random number generator set again to the seed of the simulation (so that a function given as \code{statistics} that uses random numbers gives reproducible results), and, unless \code{keepSimulations = TRUE}, only they are kept in memory. A function given as \code{statistics} that is run on parallel cores must be self-contained (use \code{pkg::fun} for functions of other packages). \cr\cr The phylogeny is passed to R in the newick format and parsed to an object of class "phylo" with the function \code{\link[ape]{read.tree}} from the \pkg{ape} package.
#' @seealso \code{\link{calculateSummaryStatistics}}; the vignette "EcoPhyloSim user guide" (\code{vignette("PhyloSimManual", package = "EcoPhyloSim")}) has an example of a reference table with the package abc.
#' @family simulation
#' @family summary statistics
#' @example /inst/examples/runSimulationBatch-help.R
#' @importFrom foreach foreach %dopar% %do%
#' @export
#'
runSimulationBatch <- function(pars, fixed = list(), statistics = NULL, which.result = NULL,
                               keepSimulations = FALSE, saveSimulations = NULL,
                               parallel = FALSE, onError = c("stop", "NA"), progress = TRUE){
  onError <- match.arg(onError)
  checkmate::assert_flag(keepSimulations)
  checkmate::assert_string(saveSimulations, min.chars = 1, null.ok = TRUE)
  checkmate::assert_flag(progress)
  parallel <- .nCores(parallel)
  checkmate::assert_list(fixed, names = "unique")
  if (!is.null(statistics) && !is.function(statistics)) .checkStatistics(statistics)

  # the parameter sets, all checked before the first simulation runs
  if (is.data.frame(pars)) {
    checkmate::assert_data_frame(pars, min.rows = 1)
    both <- intersect(names(pars), names(fixed))
    if (length(both)) stop("Given both in pars and in fixed: ", paste(both, collapse = ", "), call. = FALSE)
    row <- function(i) lapply(as.list(pars[i, , drop = FALSE]), function(v) if (is.list(v)) v[[1]] else v)
    id <- pars
    pars <- lapply(seq_len(nrow(id)), function(i)
      .errorAt(paste0("Row ", i, " of pars", if (length(fixed)) " (with fixed)"), do.call(createCompletePar, c(fixed, row(i)))))
  } else {
    checkmate::assert_list(pars, types = "list", min.len = 1)
    if (length(fixed)) stop("fixed is only used if pars is a data frame.", call. = FALSE)
    for (i in seq_along(pars)) .errorAt(paste("Element", i, "of pars"), checkPar(pars[[i]]))
    id <- data.frame(simulation = seq_along(pars))
  }
  if (!is.null(statistics) && !is.function(statistics) && !is.null(which.result) && !identical(which.result, "all"))
    for (p in pars) checkmate::assert_integerish(which.result, lower = 1, upper = length(modelGenerations(p)),
                                                 any.missing = FALSE, min.len = 1, .var.name = "which.result")

  files <- paths <- NULL
  if (!is.null(saveSimulations)) {
    files <- file.path(saveSimulations, paste0("sim_", seq_along(pars), ".rds"))
    there <- files[file.exists(files)]
    if (length(there)) stop("saveSimulations does not overwrite files, but these exist: ",
                            paste(there, collapse = ", "), call. = FALSE)
    dir.create(saveSimulations, showWarnings = FALSE, recursive = TRUE)
    if (!dir.exists(saveSimulations)) stop("Could not create the folder ", saveSimulations, call. = FALSE)
    paths <- file.path(normalizePath(saveSimulations), basename(files)) # the workers may have another working directory
  }

  fun <- if (!is.null(statistics)) .statisticsFun(statistics, which.result, keepSimulations,
                                                  taken = c(names(id), "scenario", "seed", "error", "file"))
  out <- .runBatch(pars, fun = fun, files = paths, parallel = parallel, onError = onError, progress = progress)

  if (is.null(statistics)) {
    class(out) <- c("EcoPhyloSimList", "PhylosimList")
    return(out)
  }

  ok <- !vapply(out, function(o) is.atomic(o) && !is.null(attr(o, "error")), logical(1)) # failed: NA with its error
  stats <- if (keepSimulations) lapply(seq_along(out), function(i) if (ok[i]) out[[i]]$stats else out[[i]]) else out
  scenario <- lapply(pars, function(p) p$scenario)
  if (!all(vapply(scenario, is.null, logical(1))) && !"scenario" %in% names(id))
    id$scenario <- vapply(scenario, function(s) if (is.null(s)) NA_character_ else as.character(s), character(1))
  id$seed <- as.integer(vapply(pars, function(p) p$seed, numeric(1)))
  id$error <- vapply(seq_along(out), function(i) if (ok[i]) NA_character_ else
    paste(as.character(attr(out[[i]], "error")), collapse = ""), character(1))
  if (!is.null(files)) id$file <- ifelse(file.exists(files), files, NA_character_)
  table <- if (any(vapply(stats, is.data.frame, logical(1)))) .bindRows(unname(stats), id = id) else {
    if (!is.function(statistics)) id[c("result", "generation", .checkStatistics(statistics))] <- NA
    id
  }

  if (!keepSimulations) return(table)
  simulations <- lapply(seq_along(out), function(i) if (ok[i]) out[[i]]$simu else out[[i]])
  names(simulations) <- names(out)
  class(simulations) <- c("EcoPhyloSimList", "PhylosimList")
  list(table = table, simulations = simulations)
}

# evaluates expr; an error starts with where, e.g. "Row 2 of pars"
.errorAt <- function(where, expr) {
  tryCatch(expr, error = function(e) stop(where, ": ", conditionMessage(e), call. = FALSE))
}

# number of cores for the argument parallel, 0 for sequential runs
.nCores <- function(parallel) {
  if (isTRUE(parallel) || identical(parallel, "auto")) return(max(1, parallel::detectCores() - 1, na.rm = TRUE))
  if (isFALSE(parallel)) return(0)
  if (!checkmate::test_count(parallel))
    stop("parallel must be FALSE, TRUE, \"auto\" or the number of cores.", call. = FALSE)
  parallel
}

# function computed where a simulation runs, for the argument statistics of runSimulationBatch():
# its statistics as a data frame (with R's random numbers set to its seed), and the simulation if keep.
# taken are the names of the other columns of the table.
# Defined outside runSimulationBatch(), so that only these arguments are sent to the parallel workers
.statisticsFun <- function(statistics, which.result, keep, taken) {
  force(which.result); force(keep); force(taken)
  f <- if (is.function(statistics)) statistics else
    function(simu) calculateSummaryStatistics(simu, which.result = which.result, statistics = statistics)
  .seeded(function(simu) {
    s <- f(simu)
    if (!length(s) || !NROW(s)) stop("statistics returned no values.", call. = FALSE)
    if (is.null(names(s)) || !all(nzchar(names(s))))
      stop("statistics must return a named numeric vector or a data frame.", call. = FALSE)
    both <- intersect(names(s), taken)
    if (length(both)) stop("statistics returned names of other columns of the table: ",
                           paste(both, collapse = ", "), call. = FALSE)
    s <- if (is.data.frame(s)) s else as.data.frame(as.list(s))
    if (keep) list(stats = s, simu = simu) else s
  })
}

# runs the simulations of the list pars and returns a list with, for each, the simulation or the value of
# fun of it; saves each simulation to the file in files, if given. A failed simulation gives NA with the
# attribute "error" (its message) if onError = "NA". Named after the scenarios.
.runBatch <- function(pars, fun = NULL, files = NULL, parallel = FALSE, onError = "stop", progress = TRUE) {
  ptm <- proc.time()
  say <- function(...) if (progress) message(...)
  cores <- .nCores(parallel)
  say("running ", length(pars), " batch simulations ", if (cores) "with" else "without", " parallelization")
  bar <- !cores && progress && interactive() && !isTRUE(getOption("knitr.in.progress"))

  if (cores) {
    cl <- startCluster(cores)
    on.exit({ # also if a simulation or its statistics fail
      foreach::registerDoSEQ() # otherwise the next %dopar% of the user would use the stopped cluster
      parallel::stopCluster(cl)
    }, add = TRUE)
  }
  if (bar) {
    pb <- utils::txtProgressBar(max = length(pars), style = 3)
    on.exit(if (bar) close(pb), add = TRUE) # also after an error or interrupt
  }
  `%run%` <- if (cores) `%dopar%` else `%do%`
  out <- foreach(i = seq_along(pars), .packages = "EcoPhyloSim",
                 .errorhandling = if (onError == "NA") "pass" else "stop") %run% { # fixes #158
    if (bar) utils::setTxtProgressBar(pb, i - 1) # simulations finished, also failed ones
    OUT <- suppressMessages(runSimulation(pars[[i]], progress = FALSE)) # given when pars was checked
    if (!is.null(files)) saveRDS(OUT, file = files[i])
    if (!is.null(fun)) OUT <- fun(OUT)
    OUT
  }
  if (bar) {
    utils::setTxtProgressBar(pb, length(pars))
    close(pb)
    bar <- FALSE
  }

  # named after the scenarios; "" for parameter sets without one
  scenario <- vapply(pars, function(p) if (is.null(p$scenario)) "" else as.character(p$scenario), character(1))
  if (any(nzchar(scenario))) names(out) <- scenario

  failed <- which(vapply(out, inherits, logical(1), what = "error"))
  if (length(failed) > 0) {
    warning(length(failed), " of ", length(out), " simulations failed and are NA: ",
            paste0(failed, " (", vapply(out[failed], conditionMessage, ""), ")", collapse = "; "), call. = FALSE)
    out[failed] <- lapply(out[failed], function(e) structure(NA, error = conditionMessage(e)))
  }

  # Fix timing output
  time <- proc.time() - ptm
  say("Finished after ", floor(time[3]/60), " minute(s) and ", round(time[3]%%60, 2), " second(s).")

  out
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
