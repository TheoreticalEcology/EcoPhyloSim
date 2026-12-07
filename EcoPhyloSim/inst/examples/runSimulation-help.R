## Local dispersal and environmental filtering, results saved at generations 1000 and 2000
par <- createCompletePar(x = 50, y = 50, dispersal = 1, generations = c(1000, 2000),
                         environment = 1, seed = 1)
simu <- runSimulation(par)
simu
summary(simu)

## Phylogeny, traits and spatial distribution of the last result;
## the same as plotSpatialPhylo(simu)
plot(simu)

## The result at generation 1000 (see ?"EcoPhyloSim-class" for the structure)
names(simu$Output)
plot(simu$Output$gen1000$phylogeny) # extant species only (prunePhylogeny = TRUE)
specRich(simu, which.result = 1)
