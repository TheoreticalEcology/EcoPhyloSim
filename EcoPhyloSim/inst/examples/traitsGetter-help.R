## Environmental filtering with local dispersal
simu <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000,
                                        environment = 1, seed = 1))
traits <- getAverageTraits(simu)
head(traits)

## The mean environmental trait of a species follows the environment it occupies
plot(envTrait ~ env, data = traits)
