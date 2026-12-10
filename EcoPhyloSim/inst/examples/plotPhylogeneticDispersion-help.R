## The example data pPD.pvalues contain p-values of phylogenetic dispersion (see ?pPD.pvalues)
## for 28 simulations: seven combinations of negativeDD and environment (columns)
## under four dispersal settings (rows), each evaluated with plot sizes 2 to 10.
## pPD.positions places the simulations in the plot and labels the axes; for own
## simulations, the positions must follow the order of the simulations in pvalues.
str(pPD.positions)
plotPhylogeneticDispersion(pvalues = pPD.pvalues, positions = pPD.positions,
                           title = "Example data pPD.pvalues")

## p-values of phylogeneticDispersion() for three strengths of environmental filtering
## (upper labels; lower labels: negativeDD) and plot sizes 3 to 7
pars <- lapply(c(0, 0.5, 1), function(env) createCompletePar(x = 30, y = 30, dispersal = 1,
                                                             generations = 500, environment = env, seed = 1))
simus <- runSimulationBatch(pars, progress = FALSE)
nullSimu <- runSimulationBatch(lapply(1:5, function(i) createCompletePar(x = 30, y = 30, dispersal = 1,
                                                                       generations = 500)), progress = FALSE)
set.seed(1)
frames <- lapply(simus, function(s) do.call(rbind, lapply(3:7, function(size)
  phylogeneticDispersion(s, plotSize = size, nullSimu = nullSimu))))
plotPhylogeneticDispersion(frames, positions = list(x = 1:3, y = 1, xname = c(0, 0, 0),
                                                    yname = "local", zname = c(0, 0.5, 1)))
