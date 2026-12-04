library(EcoPhyloSim)
xSize <- 30
ySize <- 30
nGenerations <- 300

par <- createCompletePar(x = xSize,
                         y = ySize,
                         generations = nGenerations)

sim <- runSimulation(par = par)

localPlots(simu = sim, plotSize = 2, nPlots = 3, plot = TRUE)

