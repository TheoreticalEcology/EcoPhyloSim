## Neutral community with local dispersal, and environmental filtering
neutral <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                           generations = 2000, seed = 1))
filtered <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                            generations = 2000, environment = 1, seed = 1))

## The species of three local plots of 10 x 10 cells (black) within the
## phylogeny of the whole community
set.seed(1) # the plots are placed at random
op <- par(mfrow = c(2, 3))
highlightLocalPhylo(neutral, plotSize = 10, nPlots = 3, title = "Neutral")
highlightLocalPhylo(filtered, plotSize = 10, nPlots = 3, title = "Environmental filtering")
par(op)
