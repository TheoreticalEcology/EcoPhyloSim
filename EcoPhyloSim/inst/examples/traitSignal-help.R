## Environmental filtering with local dispersal, saved at generations 1000 and 2000
simu <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1, environment = 1,
                                        generations = c(1000, 2000), seed = 1), progress = FALSE)
set.seed(1)
traitSignal(simu, nRep = 199)

## Both results
traitSignal(simu, which.result = "all", nRep = 199)
