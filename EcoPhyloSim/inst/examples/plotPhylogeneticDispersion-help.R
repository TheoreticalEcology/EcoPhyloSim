## The example data pPD.pvalues contain the p-values of calculatePhylogeneticDispersion()
## for 28 simulations: seven combinations of negativeDD and environment (columns)
## under four dispersal settings (rows), each evaluated with plot sizes 2 to 10.
## pPD.positions places the simulations in the plot and labels the axes; for own
## simulations, the positions must follow the order of the simulations in the list
## passed to calculatePhylogeneticDispersion().
str(pPD.positions)
plotPhylogeneticDispersion(pvalues = pPD.pvalues, positions = pPD.positions,
                           title = "Null model PhylMeta")
