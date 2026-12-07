## Environmental filtering with local dispersal
simu <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                        generations = 2000, environment = 1, seed = 1))

## Compare the MPD of 10 local plots of 10 x 10 cells with 50 null communities
## drawn from the abundances of the whole community
set.seed(1)
p <- nullModel(simu, localPlotSize = 10, numberOfPlots = 10, repetitions = 50)
p # small values: closer relatives than expected; values near 1: more distant ones

## Null communities drawn from the abundances in the local plots
nullModel(simu, abundance = TRUE, localPlotSize = 10, numberOfPlots = 10, repetitions = 50)
