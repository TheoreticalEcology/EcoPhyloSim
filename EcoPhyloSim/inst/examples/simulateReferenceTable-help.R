## Parameters drawn from a prior, and the default statistics of each simulation
set.seed(1)
prior <- data.frame(specRate = runif(3, 1, 5), negativeDD = runif(3, 0, 1))
ref <- simulateReferenceTable(prior, fixed = list(x = 20, y = 20, generations = 200), progress = FALSE)
ref

## Own statistics: a function of a simulation
ref2 <- simulateReferenceTable(prior, fixed = list(x = 20, y = 20, generations = 200), progress = FALSE,
                               statistics = function(simu) c(richness = specRich(simu)))
