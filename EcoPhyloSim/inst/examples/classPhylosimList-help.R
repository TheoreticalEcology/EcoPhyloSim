pars <- list(createCompletePar(x = 30, y = 30, dispersal = 1, generations = 1000, seed = 1),
             createCompletePar(x = 30, y = 30, dispersal = 1, generations = 1000,
                               environment = 1, seed = 1))
simuList <- runSimulationBatch(pars, progress = FALSE)
simuList
summary(simuList)
plot(simuList, plotTraits = FALSE) # one plot per simulation
summary(simuList[[2]])             # a single simulation
