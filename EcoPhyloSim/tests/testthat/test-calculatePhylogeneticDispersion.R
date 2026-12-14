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
  set.seed(1)
  out <- calculatePhylogeneticDispersion(list(simu), plotSize = 3, nPlots = 5, nRep = 5)
  set.seed(1)
  expect_identical(calculatePhylogeneticDispersion(list(unclass(simu)), plotSize = 3, nPlots = 5, nRep = 5), out) # unclassed lists, as before 0.3.3
})

test_that("calculatePhylogeneticDispersion gives the p-values of phylogeneticDispersion() (#204)", {
  simus <- lapply(1:2, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(100, 200),
                                                   specRate = 2, seed = s))
  set.seed(1)
  out <- calculatePhylogeneticDispersion(simus, plotSize = c(3, 5), nPlots = 4, nRep = 10, which.result = "all")
  set.seed(1)
  for (t in 1:2) for (k in 1:2) for (size in c(3, 5)) # same order as up to 0.3.2
    expect_identical(out[[t]][[k]][[as.character(size)]],
                     phylogeneticDispersion(simus[[k]], which.result = t, plotSize = size, nPlots = 4, nRep = 10)$p)
})

test_that("the unused arguments reduce and fun of calculatePhylogeneticDispersion are deprecated (#204)", {
  small <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 100, specRate = 2, seed = 1)
  expect_warning(EcoPhyloSim::calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5, fun = "mpd"),
                 "reduce and fun are deprecated")
  expect_warning(EcoPhyloSim::calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5, reduce = TRUE),
                 "reduce and fun are deprecated")
})
