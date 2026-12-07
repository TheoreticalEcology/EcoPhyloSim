simu <- runSimulation(createCompletePar(x = 50, y = 50, generations = c(1000, 2000), seed = 1))
specRich(simu)                   # last result (generation 2000)
specRich(simu, which.result = 1) # generation 1000
expectedRichness(specRate = 1, dimensions = 50) # neutral expectation
