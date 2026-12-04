 library(EcoPhyloSim)
# Define a parameter set
par <- createCompletePar(x = 50, y = 50, dispersal = 1 , generations = c(500, 1000),
        negativeDD = 0, environment = 0, specRate = 1, fission = 0, redQueen=0, redQueenStrength=0,
        protracted=0)

# Run the model
simu <- runSimulation(par)

plot(simu)

# Look at the phylogeny (requires package 'ape')
require(ape)

# Get the phylogeny of the last run. In this example this is after 1000 generations.
phylogeny <- simu$Output[[2]]$phylogeny

# Display the results (with the default prunePhylogeny = TRUE, only extant species)
plot(phylogeny)

#Look at the species area relation
sac(simu, plotSize = c(1,10,30,50), nPlots = 100, plot= TRUE)