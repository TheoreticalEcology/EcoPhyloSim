## Local dispersal and environmental filtering on 50 x 50 cells, with results
## saved at generations 1000 and 2000
par <- createCompletePar(x = 50, y = 50, dispersal = 1, generations = c(1000, 2000),
                         environment = 1, seed = 1)
simu <- runSimulation(par)
simu

## Faster evolution of the competition trait during the first 1000 generations
## (see the arguments negativeDDKernel and burnIn)
par <- createCompletePar(x = 50, y = 50, dispersal = 1, generations = c(1000, 2000),
                         negativeDD = 1,
                         burnIn = list(generations = 1000, traitEvolution = c(0.01, 0.05, 0.01)))
