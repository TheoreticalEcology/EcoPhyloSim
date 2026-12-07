## Neutral communities with global and with local dispersal; with local dispersal,
## species are spatially clustered, so that small plots contain fewer species.
## The local results are saved at generations 500, 1000 and 2000.
global <- runSimulation(createCompletePar(x = 50, y = 50, generations = 2000, seed = 1))
local <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                         generations = c(500, 1000, 2000), seed = 1))

set.seed(1) # the subplots are placed at random
op <- par(mfrow = c(1, 2))
sac(global, title = "Global dispersal")
sac(local, title = "Local dispersal")

## All recorded generations in one plot, and nested subplots of chosen sizes
sac(local, which.result = "all", title = "Local, generations 500 to 2000")
sac(local, plotSize = c(2, 5, 10, 20, 40), nPlots = 20, nested = TRUE,
    title = "Local, nested subplots")
par(op)

## Mean species richness per plot area without a plot
sac(local, plotSize = c(5, 10, 20), plot = FALSE)
