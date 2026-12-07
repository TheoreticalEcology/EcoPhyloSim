# deprecation warnings at every call, not only at the first (#212)
options(EcoPhyloSim.warnOnce = FALSE)

# Hand-built EcoPhyloSim object for tests of the analysis functions without a simulation.
# Each element of 'mats' is the species matrix of one recorded generation.
fakeSimulation <- function(mats) {
  if (is.matrix(mats)) mats <- list(mats)
  structure(list(Model = list(x = ncol(mats[[1]]), y = nrow(mats[[1]]), generations = seq_along(mats)),
                 Output = lapply(mats, function(m) list(specMat = m, traitMat = m, envMat = m, compMat = m))),
            class = c("EcoPhyloSim", "PhyloSim"))
}

# Simulation without the console output of runSimulation()
quietSimulation <- function(...) {
  out <- NULL
  invisible(capture.output(out <- runSimulation(createCompletePar(...))))
  out
}
