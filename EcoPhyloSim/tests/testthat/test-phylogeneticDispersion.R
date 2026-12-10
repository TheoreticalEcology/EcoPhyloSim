# nullModel() and calculatePhylogeneticDispersion() are deprecated (#204); their tests are kept until they are removed
nullModel <- function(...) suppressWarnings(EcoPhyloSim::nullModel(...))
calculatePhylogeneticDispersion <- function(...) suppressWarnings(EcoPhyloSim::calculatePhylogeneticDispersion(...))

test_that("calculatePhylogeneticDispersion accepts several results", {
  simu <- quietSimulation(x = 20, y = 20, dispersal = "global", generations = c(50, 100), specRate = 10, seed = 1)
  out <- calculatePhylogeneticDispersion(simu, plotSize = 3, nPlots = 5, nRep = 5,
                                         which.result = c(1, 2)) # #131
  expect_length(out, 2)
  for (t in 1:2) expect_length(out[[t]][[1]][["3"]], 5)
  expect_error(calculatePhylogeneticDispersion(simu, which.result = 3), "which.result")
})

test_that("calculatePhylogeneticDispersion gives the p-values of phylogeneticDispersion() with one set of neutral simulations per simulation (#204)", {
  simus <- lapply(1:2, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(100, 200),
                                                   specRate = 2, seed = s))
  set.seed(1)
  out <- calculatePhylogeneticDispersion(simus, plotSize = c(3, 5), nPlots = 4, nRep = 10, which.result = "all")
  set.seed(1)
  for (k in 1:2) {
    nullSimu <- EcoPhyloSim:::.neutralSimulations(simus[[k]], c(100, 200), nSim = 10)
    expect_length(nullSimu, 10)
    for (t in 1:2) for (size in c(3, 5))
      expect_identical(out[[t]][[k]][[as.character(size)]],
                       phylogeneticDispersion(simus[[k]], which.result = t, plotSize = size, nPlots = 4, nRep = 10,
                                              nullSimu = nullSimu)$p)
  }
})

test_that("the unused arguments reduce and fun of calculatePhylogeneticDispersion are deprecated (#204)", {
  small <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 100, specRate = 2, seed = 1)
  expect_warning(EcoPhyloSim::calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5, fun = "mpd"),
                 "reduce and fun are deprecated")
  expect_warning(EcoPhyloSim::calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5, reduce = TRUE),
                 "reduce and fun are deprecated")
})
