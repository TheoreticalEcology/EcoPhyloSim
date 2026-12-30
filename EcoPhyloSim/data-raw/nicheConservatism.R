# Creates EcoPhyloSim/vignettes/nicheConservatism.csv, which the vignette
# ModelDescription.Rmd (section "Trait evolution and niche conservatism") plots:
# Blomberg's K of the environmental trait and the share of phylogenetically
# clustered plots of 27 simulations, one row each. The seeds (1 to 3 per setting)
# are in the table. Takes about 5 minutes on one core.
# Install the package from the checkout first, then run from the repository root:
#   Rscript EcoPhyloSim/data-raw/nicheConservatism.R
# Last run: R 4.6.2, EcoPhyloSim 0.3.3.9000 (3cc46f6), picante 1.8.4, ape 5.8-1

library(EcoPhyloSim)
nicheRun <- function(evo, jump, seed) {
  par <- createCompletePar(x = 50, y = 50, generations = 3000, specRate = 2, environment = 1,
                           fitnessActsOn = "recruitment", traitEvolution = evo,
                           traitSpeciationJump = jump, seed = seed)
  simu <- runSimulation(par, progress = FALSE)
  phy <- simu$Output[[1]]$phylogeny
  traits <- getAverageTraits(simu)
  envTrait <- setNames(traits$envTrait, paste0("s", traits$species))
  set.seed(seed)
  comm <- localPlots(simu, plotSize = 5, nPlots = 30, community = TRUE)$communityTable
  p <- picante::ses.mpd(comm, ape::cophenetic.phylo(phy), null.model = "taxa.labels", runs = 99)$mpd.obs.p
  c(K = picante::Kcalc(envTrait[phy$tip.label], phy), clustered = mean(p <= 0.05, na.rm = TRUE))
}
niche <- expand.grid(seed = 1:3, evo = c(0.01, 0.03, 0.1), jump = c(0, 0.3, 1))
niche <- cbind(niche, t(mapply(nicheRun, niche$evo, niche$jump, niche$seed)))
write.csv(niche, "EcoPhyloSim/vignettes/nicheConservatism.csv", row.names = FALSE)
