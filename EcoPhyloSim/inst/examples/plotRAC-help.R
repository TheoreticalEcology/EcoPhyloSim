## Neutral community and environmental filtering, both with local dispersal;
## the neutral results are saved at generations 500, 1000 and 2000
neutral <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                           generations = c(500, 1000, 2000), seed = 1))
filtered <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                            generations = 2000, environment = 1, seed = 1))

op <- par(mfrow = c(1, 2))
rac(neutral, title = "Neutral")
rac(filtered, title = "Environmental filtering")

## All recorded generations in one plot, and a bar plot
rac(neutral, which.result = "all", title = "Neutral, generations 500 to 2000")
rac(filtered, type = "bar", title = "Environmental filtering")
par(op)

## The ranked abundances without a plot
head(rac(filtered, plot = FALSE))
