## Neutral community, saved at generations 500 and 1000
simu <- runSimulation(createCompletePar(x = 30, y = 30, generations = c(500, 1000), seed = 1),
                      progress = FALSE)
fits <- sadFit(simu)
fits

## The rank abundance models ordered by AIC (only valid fits)
aic <- fits[fits$parameter == "AIC" & fits$valid, ]
aic[order(aic$value), c("model", "value")]

## Fisher's alpha in both results
fits2 <- sadFit(simu, which.result = "all")
fits2[fits2$model == "logseries", ]
