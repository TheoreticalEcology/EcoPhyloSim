## Neutral community, results saved at generations 1000 and 2000
simu <- runSimulation(createCompletePar(x = 50, y = 50, generations = c(1000, 2000), seed = 1))

## Species IDs of the last result, and of all results
getSpecies(simu)
getSpecies(simu, which.result = "all")
