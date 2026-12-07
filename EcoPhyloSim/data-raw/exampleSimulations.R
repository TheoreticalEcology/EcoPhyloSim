# Brings the three example simulations simu.envcom.local, simu.neutral.local and
# simu.neutral.global to the names of version 0.3.3 (#212), without simulating
# again: the simulations themselves were made with runSimulation() of an early
# version (no script in the repository) and are kept unchanged. Renamed are
# Model$runs (generations), Model$density and Model$densityCut (negativeDD,
# negativeDDCut); the elements of Output are named after their generation (gen<n>)
# and the objects get the class of version 0.3.3.
# Run from the repository root with R 4.6.2:  Rscript EcoPhyloSim/data-raw/exampleSimulations.R
for (name in c("simu.envcom.local", "simu.neutral.local", "simu.neutral.global")) {
  file <- file.path("EcoPhyloSim/data", paste0(name, ".rda"))
  e <- new.env()
  load(file, envir = e)
  s <- e[[name]]
  if (!is.null(s$Model$runs)) {
    old <- c(runs = "generations", density = "negativeDD", densityCut = "negativeDDCut")
    names(s$Model)[names(s$Model) %in% names(old)] <- old[names(s$Model)[names(s$Model) %in% names(old)]]
  }
  names(s$Output) <- paste0("gen", format(s$Model$generations, scientific = FALSE, trim = TRUE))
  class(s) <- c("EcoPhyloSim", "PhyloSim")
  assign(name, s, envir = e)
  save(list = name, envir = e, file = file, compress = "bzip2", version = 2)
}
