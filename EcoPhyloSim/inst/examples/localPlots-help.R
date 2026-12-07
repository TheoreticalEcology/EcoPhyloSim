## Neutral community with local dispersal
simu <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                        generations = 2000, seed = 1))

## Three random plots of 10 x 10 cells, shown in the grid, with a community table
set.seed(1)
plots <- localPlots(simu, plotSize = 10, nPlots = 3, community = TRUE, plot = TRUE)
plots$communityTable # abundances of the species (columns) in the plots (rows)

## Nested plots of 2, 5 and 10 cells edge length
nested <- localPlots(simu, plotSize = c(2, 5, 10), nPlots = 2, nested = TRUE)
sapply(nested$subPlots, function(m) length(unique(as.vector(m)))) # species per plot
