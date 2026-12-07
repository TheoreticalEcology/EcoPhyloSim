## 1. Parameters: local dispersal and environmental filtering on 50 x 50 cells
par <- createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000,
                         environment = 1, seed = 1)

## 2. Simulation
simu <- runSimulation(par)
summary(simu)

## 3. Plots and analyses
plot(simu) # the same as plotSpatialPhylo(simu)
rac(simu)

## 4. Summary statistics
calculateSummaryStatistics(simu)
