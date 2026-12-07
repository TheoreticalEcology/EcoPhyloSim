simu <- runSimulation(createCompletePar(x = 50, y = 50, generations = 2000, seed = 1))
collessImbalance(simu)                # raw index
collessImbalance(simu, norm = "yule") # as in summary(simu)
