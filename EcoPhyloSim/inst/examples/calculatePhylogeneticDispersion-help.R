## Neutral community and environmental filtering, both with local dispersal
pars <- list(createCompletePar(x = 30, y = 30, dispersal = 1, generations = 1000, seed = 1),
             createCompletePar(x = 30, y = 30, dispersal = 1, generations = 1000,
                               environment = 1, seed = 1))
simuList <- runSimulationBatch(pars, progress = FALSE)

## p-values of 10 local plots for plot sizes 5 and 10, with 50 null communities each
set.seed(1)
pValues <- calculatePhylogeneticDispersion(simuList, plotSize = c(5, 10), nPlots = 10,
                                           nRep = 50)

## Mean p-value per simulation (columns) and plot size (rows) of the last result
sapply(pValues[[1]], function(simulation) sapply(simulation, mean, na.rm = TRUE))
