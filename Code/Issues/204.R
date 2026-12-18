# #204: phylogenetic dispersion of neutral simulations, with the metacommunity null
# model (null communities drawn from the whole grid, without space) and the neutral
# null model of phylogeneticDispersion(). In a neutral model, the share of plots with
# p < 0.05 should be about 5%. The numbers are quoted in ?phylogeneticDispersion.
# Takes about 20 seconds on one core.
library(EcoPhyloSim)
share <- function(p) sprintf("p < 0.025: %5.1f%%   p < 0.05: %5.1f%%   (%d plots)",
                             100 * mean(p < 0.025, na.rm = TRUE), 100 * mean(p < 0.05, na.rm = TRUE), sum(!is.na(p)))
for (disp in list(1, "global")) {
  seed0 <- if (identical(disp, 1)) 100 else 200
  sims <- lapply(1:20, function(i) runSimulation(createCompletePar(x = 30, y = 30, dispersal = disp, generations = 1000,
                                                                   seed = seed0 + i), progress = FALSE))
  # 20 plots of 10 x 10 cells per simulation; the neutral null model uses the other 19 simulations
  p <- function(null) {
    set.seed(1)
    unlist(lapply(seq_along(sims), function(i)
      phylogeneticDispersion(sims[[i]], null = null, nullSimu = if (null == "neutral") sims[-i], nPlots = 20)$p))
  }
  neutral <- p("neutral")
  cat("\nNeutral model, 30 x 30 cells, 1000 generations, dispersal =", disp, "\n")
  cat("  null = \"metacommunity\": ", share(p("metacommunity")), "\n")
  cat("  null = \"neutral\":       ", share(neutral), "\n")
  # the plots of one simulation are dependent: share of its plots with p < 0.05
  perSim <- tapply(neutral < 0.05, rep(seq_along(sims), each = 20), mean, na.rm = TRUE)
  cat("  null = \"neutral\", share per simulation:", round(sort(perSim), 2), "\n")
}
