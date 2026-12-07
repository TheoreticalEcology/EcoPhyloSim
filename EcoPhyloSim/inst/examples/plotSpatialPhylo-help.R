## Neutral community with local dispersal, results saved at generations 1000 and 2000
neutral <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                           generations = c(1000, 2000), seed = 1))

## Phylogeny, traits and spatial distribution of the last result
plotSpatialPhylo(neutral)

## Phylogeny and spatial distribution only, or the phylogeny with the traits
plotSpatialPhylo(neutral, plotTraits = FALSE)
plotSpatialPhylo(neutral, type = "phylogeny")

## The first recorded generation (1000)
plotSpatialPhylo(neutral, which.result = 1)

## Environmental filtering: the environmental traits of the species follow
## the gradient of the environment; plot() is the same as plotSpatialPhylo()
filtered <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                            generations = 2000, environment = 1, seed = 1))
plot(filtered)
