## Neutral communities with global and with local dispersal
global <- runSimulation(createCompletePar(x = 30, y = 30, generations = 1000, seed = 1),
                        progress = FALSE)
local <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1,
                                         generations = c(500, 1000), seed = 1), progress = FALSE)

## With global dispersal, sameSpecies is close to the value for a random placement
## at all distances; with local dispersal, conspecifics are aggregated at short distances
spatialAggregation(global)
agg <- spatialAggregation(local)
agg

plot(sameSpecies ~ distance, data = agg, log = "x", type = "b", ylim = c(0, 1),
     ylab = "Share of pairs with the same species")
abline(h = agg$expected[1], lty = 2)

## Several results, and chosen distances
spatialAggregation(local, which.result = "all", distances = 1:3)
