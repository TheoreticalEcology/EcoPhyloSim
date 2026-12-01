## Define a parameter set
par <- createCompletePar(x = 50, y = 50, dispersal = "global", generations = c(500,1000),
        negativeDD = 1, environment = 0.5, specRate = 1)

## Run the model
simu <- runSimulation(par)

## Faster evolution of the competition trait during the first 1000 generations
par <- createCompletePar(x = 50, y = 50, dispersal = 1, generations = c(1000, 2000), negativeDD = 1,
        burnIn = list(generations = 1000, traitEvolution = c(0.01, 0.05, 0.01)))
