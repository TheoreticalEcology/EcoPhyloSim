## Neutral community with global dispersal
simu <- runSimulation(createCompletePar(x = 50, y = 50, generations = 2000, seed = 1))

## Reconstruct the phylogeny from the neutral traits
rePhyl <- phyloReconstruct(simu)

## Compare it with the true phylogeny of the simulation
op <- par(mfrow = c(1, 2))
plot(simu$Output[[1]]$phylogeny, main = "Simulated")
plot(rePhyl, main = "Reconstructed")
par(op)
