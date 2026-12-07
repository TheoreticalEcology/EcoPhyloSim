## Environmental filtering with local dispersal
simu <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000,
                                        environment = 1, seed = 1))

## Traits of the individuals of the first species
traits <- getSpeciesTraits(simu, getSpecies(simu)[1])
head(traits)
hist(traits$envTrait, main = "Environmental trait of a species")
