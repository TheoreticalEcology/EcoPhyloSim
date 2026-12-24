## Two parameter sets: neutral community and environmental filtering,
## both with local dispersal
pars <- list(createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000, seed = 1),
             createCompletePar(x = 50, y = 50, dispersal = 1, generations = 2000,
                               environment = 1, seed = 1))

## Run them one after the other; the result is an EcoPhyloSimList
simuList <- runSimulationBatch(pars)
simuList

## Compare the results, here with the species area curves
op <- par(mfrow = c(1, 2))
sac(simuList[[1]], title = "Neutral")
sac(simuList[[2]], title = "Environmental filtering")
par(op)

## A table of parameters drawn from a prior and the descriptive statistics of
## each simulation, e.g. as a reference table for approximate Bayesian computation
set.seed(1)
prior <- data.frame(specRate = runif(3, 1, 5), negativeDD = runif(3, 0, 1))
ref <- runSimulationBatch(prior, fixed = list(x = 20, y = 20, generations = 200),
                          statistics = "descriptive", progress = FALSE)
ref

\donttest{
## Three replicates of a smaller neutral simulation with different seeds, run on
## two cores; only the number of species of each simulation is kept
replicates <- lapply(1:3, function(seed) createCompletePar(x = 30, y = 30, generations = 1000,
                                                           seed = seed))
runSimulationBatch(replicates, parallel = 2,
                   statistics = function(simu) c(richness = specRich(simu)))
}
