# Compares the tree statistics of EcoPhyloSim with the package treestats (#139, #212 D10):
# the Colless index (raw, Yule- and PDA-normalized, internal .collessIndex()) and the gamma
# statistic (ape::gammaStat(), used by calculateSummaryStatistics() and summary()), on random
# coalescent trees and on the extant trees of simulations. treestats is not a dependency of the
# package, so this check runs only here, not on CRAN or in GitHub Actions.
# Run from the repository root with the current package and treestats from CRAN
# (written for treestats 1.71.13): Rscript Code/Tests/treestats-check.R
devtools::load_all("EcoPhyloSim", quiet = TRUE)
if (!requireNamespace("treestats", quietly = TRUE)) stop("install treestats from CRAN first")

set.seed(1)
trees <- c(lapply(c(5, 20, 100), function(n) ape::rcoal(n)), # ultrametric, as gamma requires
           lapply(1:3, function(s) {
             simu <- runSimulation(createCompletePar(x = 30, y = 30, generations = 500, specRate = 2,
                                                     dispersal = 1, seed = s), progress = FALSE)
             EcoPhyloSim:::.extantTree(simu$Output[[1]])
           }))
res <- do.call(rbind, lapply(trees, function(phy) {
  phy <- ape::multi2di(phy, random = FALSE) # treestats needs binary trees for the Colless index
  data.frame(tips = ape::Ntip(phy),
             colless = EcoPhyloSim:::.collessIndex(phy) - treestats::colless(phy),
             yule = EcoPhyloSim:::.collessIndex(phy, norm = "yule") - treestats::colless(phy, normalization = "yule"),
             pda = EcoPhyloSim:::.collessIndex(phy, norm = "pda") - treestats::colless(phy, normalization = "pda"),
             gamma = ape::gammaStat(phy) - treestats::gamma_statistic(phy))
}))
print(res) # differences; at 2026-12-04 at most about 2e-7 (gamma) and 3e-8 (pda), from rounding
stopifnot(all(abs(as.matrix(res[-1])) < 1e-6))
cat("EcoPhyloSim and treestats agree.\n")
