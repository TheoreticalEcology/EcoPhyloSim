test_that("calculateSummaryStatistics returns the descriptive statistics (#212)", {
  simu <- quietSimulation(x = 20, y = 20, specRate = 2, generations = 200, seed = 1, negativeDD = 0.5, environment = 0.5)
  summStat <- calculateSummaryStatistics(simu)
  expect_s3_class(summStat, "data.frame")
  expect_named(summStat, c("result", "generation", "richness", "shannon", "conspecificNeighbors", "corTraitEnv",
                           "colless", "gamma", "meanSpeciesAge"))
  expect_false(anyNA(summStat))
  expect_equal(summStat$richness, specRich(simu))
  expect_equal(calculateSummaryStatistics(simu, statistics = c("shannon", "richness"))$richness, specRich(simu))
  expect_error(calculateSummaryStatistics(simu, statistics = "racAuc"), "statistics")
  expect_error(calculateSummaryStatistics(simu, statistics = "legacy"), "statistics") # removed in 0.4 (#203)
})

test_that("calculateSummaryStatistics uses the last result if generations has several values", {
  simu <- quietSimulation(x = 20, y = 20, specRate = 2, generations = c(100, 200), seed = 1)
  expect_equal(calculateSummaryStatistics(simu)$richness, specRich(simu))
  all <- calculateSummaryStatistics(simu, which.result = "all")
  expect_equal(all$generation, c(100, 200))
  expect_equal(all$result, c("gen100", "gen200"))
  expect_equal(all$richness, c(specRich(simu, which.result = 1), specRich(simu)))
  expect_error(calculateSummaryStatistics(simu, which.result = 3), "which.result")
})

test_that("the gamma statistic resolves polytomies (#169)", {
  skip_on_cran() # calculateSummaryStatistics(), slow
  simu <- quietSimulation(x = 30, y = 30, specRate = 20, generations = 200, seed = 1,
                          convertToBinaryTree = FALSE)
  phy <- simu$Output[[1]]$phylogeny
  expect_false(ape::is.binary(phy))
  gamma <- ape::gammaStat(ape::multi2di(phy, random = FALSE))
  expect_equal(calculateSummaryStatistics(simu)$gamma, gamma)
  expect_output(print(summary(simu)), paste("Gamma: ", format(gamma)), fixed = TRUE)
  expect_equal(summary(simu)$colless, collessImbalance(simu, norm = "yule")) # #139
})

test_that("print() and summary() show a call that runs (#212)", {
  for (dispersal in list(1, "global")) {
    simu <- quietSimulation(x = 10, y = 12, dispersal = dispersal, generations = c(5, 10), seed = 1)
    rerun <- suppressWarnings(eval(parse(text = summary(simu)$call)))
    shown <- c("x", "y", "dispersal", "generations", "negativeDD", "environment", "specRate")
    expect_equal(rerun$Model[shown], simu$Model[shown])
  }
  simu.neutral.local$Model$generations <- 5
  expect_no_error(suppressWarnings(eval(parse(text = summary(simu.neutral.local)$call)))) # logical environment
  for (dispersal in list("global", function(n) { d <- rexp(n, 1); d })) {
    simu <- NeutralMod(x = 10, y = 10, dispersal = dispersal, generations = 5, seed = 1, progress = FALSE)
    expect_match(summary(simu)$call, "^NeutralMod\\(")
    invisible(capture.output(rerun <- eval(parse(text = summary(simu)$call))))
    expect_equal(rerun$Model$dispersal, simu$Model$dispersal)
  }
})

test_that("runSimulation() stores the summaries with the last result (#212)", {
  simu <- quietSimulation(x = 10, y = 10, specRate = 2, generations = c(50, 100), seed = 1, calculateSummaries = TRUE)
  expect_equal(simu$Output[[2]]$summaries$richness, specRich(simu))
  expect_true(is.na(simu$Output[[1]]$summaries))
  expect_warning(one <- quietSimulation(x = 10, y = 10, specRate = 0, generations = 5, seed = 1), "Only one species") # colless etc. are NA
  expect_equal(nrow(calculateSummaryStatistics(one)), 1)
})
