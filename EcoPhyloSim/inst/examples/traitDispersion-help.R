## Environmental filtering with local dispersal
simu <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1, environment = 1,
                                        generations = 1000, seed = 1), progress = FALSE)
set.seed(1)
disp <- traitDispersion(simu, nRep = 199)
head(disp)

## Mean standardized effect size and share of plots with p < 0.05 per trait: the
## environmental trait is more clustered than the neutral trait, which shows the
## clustering from local dispersal alone
aggregate(cbind(ses, clustered = p < 0.05) ~ trait, data = disp, FUN = mean)
