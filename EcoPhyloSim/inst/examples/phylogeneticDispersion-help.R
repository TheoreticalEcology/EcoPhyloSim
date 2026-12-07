## Neutral community and environmental filtering, both with local dispersal
pars <- list(createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000, seed = 1),
             createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000,
                               environment = 1, seed = 1))
simuList <- runSimulationBatch(pars, progress = FALSE)

## p-values of 10 local plots for plot sizes 5 and 10, with 50 null communities each
set.seed(1)
pValues <- calculatePhylogeneticDispersion(simuList, plotlengths = c(5, 10), plots = 10,
                                           replicates = 50)

## Mean p-value per simulation (columns) and plot size (rows) of the last result
sapply(pValues[[1]], function(simulation) sapply(simulation, mean, na.rm = TRUE))

## A single simulation
calculatePhylogeneticDispersion(simuList[[2]], plotlengths = 10, plots = 10, replicates = 50)
