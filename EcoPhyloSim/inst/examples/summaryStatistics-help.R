## Environmental filtering with local dispersal, results at generations 1000 and 2000
simu <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                        generations = c(1000, 2000), environment = 1, seed = 1))

## Descriptive statistics of the last result, and of all results
calculateSummaryStatistics(simu)
calculateSummaryStatistics(simu, which.result = "all")

## A selection of statistics
calculateSummaryStatistics(simu, statistics = c("richness", "corTraitEnv"))
