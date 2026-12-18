## Neutral model with local dispersal: related species occur close together
simu <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1,
                                        generations = 1000, seed = 1), progress = FALSE)

## Compared with null communities drawn from the whole grid (the default),
## many plots look phylogenetically clustered (small p)
set.seed(1)
meta <- phylogeneticDispersion(simu)
mean(meta$p < 0.05, na.rm = TRUE)
head(meta)

## Other metrics: mean nearest taxon distance and Faith's PD, one row per metric and plot;
## their null communities keep the number of species of each plot, so the shares of
## small p are not comparable with those of MPD
set.seed(1)
metrics <- phylogeneticDispersion(simu, metric = c("mpd", "mntd", "pd"))
tapply(metrics$p < 0.05, metrics$metric, mean, na.rm = TRUE)

## Compared with neutral simulations of the same grid, dispersal and speciation
## rate, the clustering due to dispersal limitation is accounted for: over many
## neutral simulations, 5% of the plots have p < 0.05. The plots of one simulation
## share its phylogeny, so this share varies between simulations (about half of
## the plots in this one, where the metacommunity null model gives 70%)
set.seed(1)
neutral <- phylogeneticDispersion(simu, null = "neutral", nSim = 5)
mean(neutral$p < 0.05, na.rm = TRUE)

\donttest{
## Neutral simulations can be reused, e.g. for a simulation with
## environmental filtering, or for other plot sizes
pars <- lapply(1:5, function(i) createCompletePar(x = 30, y = 30, dispersal = 1,
                                                    generations = 1000))
nullSimu <- runSimulationBatch(pars, progress = FALSE)
env <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1, environment = 1,
                                       generations = 1000, seed = 2), progress = FALSE)
set.seed(1)
d <- phylogeneticDispersion(env, null = "neutral", nullSimu = nullSimu)
summary(d$ses)
d5 <- phylogeneticDispersion(env, plotSize = 5, null = "neutral", nullSimu = nullSimu)
}
