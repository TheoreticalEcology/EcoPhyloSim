## Environmental filtering with local dispersal
simu <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1,
                                        generations = 1000, environment = 1, seed = 1),
                      progress = FALSE)

## p-values of 10 local plots of 10 x 10 cells, with 50 null communities;
## this is phylogeneticDispersion(simu, plotSize = 10, nPlots = 10, nRep = 50)$p
set.seed(1)
p <- nullModel(simu, plotSize = 10, nPlots = 10, nRep = 50)
p # small values: closer relatives than expected; values near 1: more distant ones
