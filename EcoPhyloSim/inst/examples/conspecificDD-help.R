## Conspecific negative density dependence and a neutral simulation, both with local
## dispersal; after 500 generations, 6 consecutive generations are recorded
dd <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1, negativeDD = 1,
                                      negativeDDCut = 2, negativeDDKernel = "species",
                                      generations = c(500, 1000:1005), seed = 1),
                    progress = FALSE)
neutral <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1,
                                           generations = c(500, 1000:1005), seed = 1),
                         progress = FALSE)

## Estimates from the intervals of one generation (1000 to 1005)
conspecificDD(dd)
conspecificDD(neutral)

## Only the last four results (generations 1002 to 1005), and a smaller neighborhood
conspecificDD(dd, which.result = 4:7)
conspecificDD(dd, which.result = 4:7, radius = 1)

## Environmental filtering without density dependence: the estimate is below 0, as
## conspecifics cluster in suitable cells, where individuals die less often
env <- runSimulation(createCompletePar(x = 30, y = 30, dispersal = 1, environment = 1,
                                       generations = c(500, 1000:1005), seed = 1),
                     progress = FALSE)
conspecificDD(env)

## With the environmental fitness of the model as a covariate, the effect of con is close to 0
d <- getMortalityData(env)
d <- d[d$interval == 1, ]
d$fitness <- exp(-0.5 * ((d$envTrait - d$env) / env$Model$nicheWidth)^2)
fit <- glm(died ~ con + fitness + factor(species), family = binomial, data = d)
summary(fit)$coefficients[c("con", "fitness"), ]
