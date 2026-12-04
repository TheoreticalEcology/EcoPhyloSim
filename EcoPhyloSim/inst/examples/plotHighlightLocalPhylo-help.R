
#Load data
data(simu.neutral.global)
data(simu.neutral.local)
data(simu.envcom.local)



#Plot clades for neutral model with global dispersal with three subplots
par(mfrow=c(1,3))
highlightLocalPhylo(simu.neutral.global, plotSize = 50, nPlots = 3)



#Plot clades for neutral model with local dispersal with three subplots
par(mfrow=c(1,3))
highlightLocalPhylo(simu.neutral.local, plotSize = 50, nPlots = 3)



#Plot clades for environment and competition model with local dispersal with three subplots
par(mfrow=c(1,3))
highlightLocalPhylo(simu.envcom.local, plotSize = 50, nPlots = 3)



#compare different plot sizes
par(mfrow=c(2,2))
highlightLocalPhylo(simu.envcom.local, plotSize = 10, nPlots =2)
highlightLocalPhylo(simu.envcom.local, plotSize = 50, nPlots =2)
