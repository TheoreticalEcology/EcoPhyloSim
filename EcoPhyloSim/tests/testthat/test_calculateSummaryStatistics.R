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
  expect_warning(calculateSummaryStatistics(simulation = simu), "deprecated")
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

test_that("the legacy statistics are deprecated and computed by .legacySummaries() (#212)", {
  simu <- quietSimulation(x = 20, y = 20, specRate = 2, generations = 200, seed = 1, negativeDD = 0.5, environment = 0.5)
  set.seed(1)
  expect_warning(legacy <- calculateSummaryStatistics(simu, statistics = "legacy"), "deprecated")
  expect_length(legacy, 16)
  expect_equal(legacy$gammaDiversity, specRich(simu))
  expect_true("meanEdgeLength" %in% names(legacy)) # formerly meanNodeAge (#139)
  set.seed(1)
  expect_equal(unlist(legacy[-(1:2)]), unlist(EcoPhyloSim:::.legacySummaries(simu)))
})

test_that("clarkEvans() places cells correctly on wide, tall and square grids (#163)", {
  set.seed(1)
  for (d in list(c(20, 50), c(50, 20), c(30, 30))) {
    mat <- matrix(sample(5, prod(d), replace = TRUE), nrow = d[1], ncol = d[2])
    expected <- mean(sapply(1:5, function(s) {
      cells <- which(mat == s, arr.ind = TRUE)
      pp <- spatstat.geom::ppp(x = cells[, "col"], y = cells[, "row"],
                               window = spatstat.geom::owin(c(0, d[2]), c(0, d[1])))
      spatstat.explore::clarkevans(pp, correction = "Donnelly")
    }))
    expect_no_warning(ce <- EcoPhyloSim:::clarkEvans(mat, correction = "Donnelly"))
    expect_equal(ce, expected)
  }
})

test_that("envSorting() is defined under strong environmental filtering (#126)", {
  data(simu.envcom.local, simu.neutral.global, envir = environment())
  expect_gt(EcoPhyloSim:::envSorting(simu.envcom.local$Output[[1]]), 0.9)
  expect_lt(EcoPhyloSim:::envSorting(simu.neutral.global$Output[[1]]), 0.05)
  # all cells count, not only the first row of the environment
  expect_equal(EcoPhyloSim:::envSorting(list(envMat = matrix(c(0, 1), 2, 2), specMat = matrix(c(1, 2), 2, 2))), 1)
  expect_identical(EcoPhyloSim:::envSorting(list(envMat = matrix(0.5, 2, 2), specMat = matrix(1:4, 2, 2))), NA_real_)
})

test_that("clarkEvans() returns NA if no species has a finite index (#126)", {
  # each species occupies a single cell
  expect_identical(suppressWarnings(EcoPhyloSim:::clarkEvans(matrix(1:4, 2, 2), correction = "Donnelly")),
                   NA_real_)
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

test_that("calculateSummaryStatistics gives NA for the plot statistics on grids with fewer than 15 cells in x or y (#157)", {
  plotStats <- c("sacAuc", "alphaDiversity", "betaDiversity", "dispersion", "varPart_1", "varPart_2")
  for (d in list(c(12, 12), c(30, 12))) {
    simu <- quietSimulation(x = d[1], y = d[2], specRate = 2, generations = 100, seed = 1)
    expect_message(summStat <- suppressWarnings(calculateSummaryStatistics(simu, statistics = "legacy")), "fewer than 15 cells")
    expect_true(all(is.na(unlist(summStat[plotStats]))))
    expect_equal(summStat$gammaDiversity, specRich(simu))
    expect_false(is.na(summStat$racAuc))
    expect_identical(suppressMessages(EcoPhyloSim:::.legacySummaries(simu, strict = TRUE)), NA)
    expect_warning(suppressMessages(calculateSummaryStatistics(simu, strict = TRUE)), "deprecated")
  }
  # the summaries are stored with the last result (#212)
  simu <- quietSimulation(x = 10, y = 10, specRate = 2, generations = c(50, 100), seed = 1, calculateSummaries = TRUE)
  expect_equal(simu$Output[[2]]$summaries$richness, specRich(simu))
  expect_true(is.na(simu$Output[[1]]$summaries))
})

test_that("the legacy dispersion is the mean sesMetacommunity of phylogeneticDispersion() (#204)", {
  simu <- quietSimulation(x = 20, y = 20, specRate = 2, generations = 200, seed = 1)
  local_mocked_bindings(phylogeneticDispersion = function(...) {
    args <<- list(...)
    data.frame(sesMetacommunity = c(-1, NA, 2))
  })
  args <- NULL
  legacy <- suppressWarnings(calculateSummaryStatistics(simu, statistics = "legacy"))
  expect_equal(legacy$dispersion, 0.5)
  expect_equal(args[c("plotSize", "nPlots", "nRep", "null", "abundanceWeighted")],
               list(plotSize = 10, nPlots = 20, nRep = 999, null = "metacommunity", abundanceWeighted = FALSE))
  expect_equal(args$which.result, 1)
})

test_that("the legacy dispersion also works for an unclassed simulation list, as before #204", {
  simu <- quietSimulation(x = 20, y = 20, specRate = 2, generations = 200, seed = 1)
  set.seed(1); classed <- suppressWarnings(calculateSummaryStatistics(simu, statistics = "legacy"))$dispersion
  set.seed(1); unclassed <- suppressWarnings(calculateSummaryStatistics(unclass(simu), statistics = "legacy"))$dispersion
  expect_false(is.na(classed))
  expect_equal(unclassed, classed)
})
