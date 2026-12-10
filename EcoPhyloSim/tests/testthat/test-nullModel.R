# nullModel() and calculatePhylogeneticDispersion() are deprecated (#204); their tests are kept until they are removed
nullModel <- function(...) suppressWarnings(EcoPhyloSim::nullModel(...))
calculatePhylogeneticDispersion <- function(...) suppressWarnings(EcoPhyloSim::calculatePhylogeneticDispersion(...))

# small, so that the neutral simulations of the null model are fast
small <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 300, specRate = 2, seed = 1)

test_that("nullModel() gives the p-values of phylogeneticDispersion() with the neutral null model (#204)", {
  set.seed(1)
  p <- nullModel(small, plotSize = 5, nPlots = 4, nRep = 20)
  set.seed(1)
  d <- phylogeneticDispersion(small, plotSize = 5, nPlots = 4, nRep = 20)
  expect_identical(p, d$p)
  expect_identical(attr(d, "null"), "neutral")
  expect_error(nullModel(small, plotSize = 0, nPlots = 2, nRep = 5), "plotSize")
})

test_that("the old argument names of nullModel() and calculatePhylogeneticDispersion() still work, with a warning (#212 D9)", {
  warnings <- function(expr) { # value and all warnings of expr
    w <- character()
    value <- withCallingHandlers(expr, warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    list(value = value, warnings = w)
  }
  set.seed(1)
  new <- nullModel(small, plotSize = 3, nPlots = 2, nRep = 5)
  set.seed(1)
  old <- warnings(EcoPhyloSim::nullModel(small, localPlotSize = 3, numberOfPlots = 2, repetitions = 5))
  expect_identical(old$value, new)
  for (renamed in c("'localPlotSize' of nullModel() is deprecated; use 'plotSize'",
                    "'numberOfPlots' of nullModel() is deprecated; use 'nPlots'",
                    "'repetitions' of nullModel() is deprecated; use 'nRep'"))
    expect_true(any(grepl(renamed, old$warnings, fixed = TRUE)), info = renamed)
  expect_error(nullModel(small, plotSize = 3, localPlotSize = 3, nPlots = 2, nRep = 5), "not also the deprecated 'localPlotSize'")
  set.seed(1)
  new <- calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5)
  set.seed(1)
  old <- warnings(EcoPhyloSim::calculatePhylogeneticDispersion(small, plotlengths = 3, plots = 2, replicates = 5))
  expect_identical(old$value, new)
  for (renamed in c("'plotlengths' of calculatePhylogeneticDispersion() is deprecated; use 'plotSize'",
                    "'plots' of calculatePhylogeneticDispersion() is deprecated; use 'nPlots'",
                    "'replicates' of calculatePhylogeneticDispersion() is deprecated; use 'nRep'"))
    expect_true(any(grepl(renamed, old$warnings, fixed = TRUE)), info = renamed)
  expect_error(calculatePhylogeneticDispersion(small, nRep = 5, replicates = 5), "not also the deprecated 'replicates'")
})

test_that("nullModel draws null communities of the size of the observed plots", {
  sizes <- list()
  local_mocked_bindings(mpd = function(samp, dis, abundance.weighted = FALSE) {
    sizes[[length(sizes) + 1]] <<- unname(rowSums(samp))
    rep(0.5, nrow(samp))
  }, .package = "picante")
  nullModel(small, plotSize = 3, nPlots = 2, nRep = 5)
  expect_equal(sizes[[1]], rep(9, 2)) # observed plots
  expect_equal(sizes[[2]], rep(9, 5)) # null communities, #132
})

test_that("options of nullModel() and calculatePhylogeneticDispersion() without a counterpart in phylogeneticDispersion() give an error (#204)", {
  expect_error(nullModel(small, abundance = TRUE, plotSize = 3, nPlots = 2, nRep = 5),
               "abundance = TRUE is no longer supported")
  expect_error(nullModel(small, plotSize = 3, nPlots = 2, nRep = 5, fun = "pd"),
               "fun = \"pd\" is no longer supported")
  for (type in c("PhylSample", "PhylPool", "SamplePool"))
    expect_error(calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5, type = type),
                 paste0("type = \"", type, "\" is no longer supported"))
})

test_that("nullModel gives NA, not p = 0, for plots with a single species (#186)", {
  # same seed, so that nullModel() draws the same plots (localPlots() is its first use of random numbers)
  set.seed(1)
  single <- rowSums(localPlots(small, plotSize = 2, nPlots = 30, community = TRUE)$communityTable > 0) == 1
  expect_true(any(single))
  set.seed(1)
  p <- nullModel(small, plotSize = 2, nPlots = 30, nRep = 20)
  expect_equal(is.na(p), unname(single))
})

test_that("nullModel gives NA p-values if all null communities have a single species (#196)", {
  expect_equal(nullModel(small, plotSize = 1, nPlots = 5, nRep = 20), rep(NA_real_, 5))
  p <- calculatePhylogeneticDispersion(small, plotSize = 1, nPlots = 5, nRep = 20)
  expect_equal(p[[1]][[1]][["1"]], rep(NA_real_, 5))
})

test_that("nullModel() and calculatePhylogeneticDispersion() are deprecated (#204)", {
  expect_warning(EcoPhyloSim::nullModel(small, plotSize = 3, nPlots = 2, nRep = 5),
                 "use phylogeneticDispersion")
  expect_warning(EcoPhyloSim::calculatePhylogeneticDispersion(small, plotSize = 3, nPlots = 2, nRep = 5),
                 "use phylogeneticDispersion")
})
