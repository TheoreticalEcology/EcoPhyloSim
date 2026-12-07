## Neutral community and environmental filtering, both with local dispersal
neutral <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                           generations = 2000, seed = 1))
filtered <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                            generations = 2000, environment = 1, seed = 1))

## Trait histograms of the species
plotTraitDistribution(neutral)

## With environmental filtering, the environmental trait follows the environment
plotTraitDistribution(filtered, type = "all")
