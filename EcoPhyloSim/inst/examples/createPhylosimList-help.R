## Two simulations, run separately
simu1 <- runSimulation(createCompletePar(x = 30, y = 30, generations = 1000, seed = 1))
simu2 <- runSimulation(createCompletePar(x = 30, y = 30, generations = 1000, specRate = 2,
                                         seed = 1))

## Combine them into an EcoPhyloSimList
simuList <- createEcoPhyloSimList(list(simu1, simu2))
summary(simuList)
