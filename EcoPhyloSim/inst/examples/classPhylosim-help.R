simu <- runSimulation(createCompletePar(x = 50, y = 50, dispersal = 1,
                                        generations = c(1000, 2000), seed = 1))
simu
summary(simu)

## Structure of the object
names(simu$Model)
names(simu$Output)
str(simu$Output$gen2000, max.level = 1)
