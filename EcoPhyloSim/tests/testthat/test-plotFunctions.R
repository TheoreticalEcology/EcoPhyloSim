simu <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 200, specRate = 2, seed = 1)

test_that("plotTraitDistribution() does not change the random number stream", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1)
  expected <- runif(1)
  set.seed(1)
  plotTraitDistribution(simu)
  expect_equal(runif(1), expected)
})

test_that("speciesColors() gives one distinct color per extant species", {
  cols <- speciesColors(ape::drop.fossil(simu$Output[[1]]$phylogeny))
  expect_setequal(names(cols), paste0("s", unique(c(simu$Output[[1]]$specMat))))
  expect_false(anyDuplicated(cols) > 0)
})

test_that("plotSpatialPhylo() leaves an outer margin for the panel titles (#217)", {
  pdf(NULL)
  on.exit(dev.off())
  local_mocked_bindings(mtext = function(...) oma <<- c(oma, par("oma")[3]), .package = "EcoPhyloSim")
  for (type in c("both", "spatial", "phylogeny")) for (plotTraits in c(TRUE, FALSE)) {
    oma <- NULL
    plotSpatialPhylo(simu, type = type, plotTraits = plotTraits)
    expect_true(length(oma) > 0 && all(oma >= 1), info = paste(type, plotTraits))
  }
  expect_error(plot(simu, plot = "spatial"), "'type', not in 'plot'") # #212
})

test_that(".imageGrid() draws x (columns) horizontally in the aspect ratio of the grid (#211)", {
  pdf(NULL, width = 7, height = 7)
  on.exit(dev.off())
  EcoPhyloSim:::.imageGrid(matrix(1:300, nrow = 10, ncol = 30))
  usr <- par("usr")
  expect_equal(usr[1:2], c(0.5, 30.5))
  expect_equal(diff(usr[1:2]) / diff(usr[3:4]), par("pin")[1] / par("pin")[2])
})

test_that("plotTraitDistribution() shows all individuals, also in bins with a single one (#212)", {
  pdf(NULL)
  on.exit(dev.off())
  dev.control("enable")
  simu$Output[[1]]$neutMat <- 0.5 + 1e-7 * simu$Output[[1]]$neutMat # very narrow range
  plotTraitDistribution(simu)
  calls <- lapply(recordPlot()[[1]], `[[`, 2)
  bars <- Filter(function(x) x[[1]]$name == "C_rect", calls)
  heights <- unlist(lapply(bars, `[[`, 5))
  expect_equal(sum(expm1(heights)), 3 * 20 * 20) # log(1 + n) for three traits
  expect_true(any(abs(heights - log(2)) < 1e-10))
  expect_lt(max(unlist(lapply(bars, function(x) x[[4]] - x[[2]]))), 0.1) # narrow bars also for a single individual
})

test_that("plotTraitDistribution() plots a community of a single species", {
  pdf(NULL)
  on.exit(dev.off())
  one <- suppressWarnings(quietSimulation(x = 10, y = 10, dispersal = 1, generations = 200, specRate = 0.01, seed = 1))
  expect_length(unique(c(one$Output[[1]]$specMat)), 1)
  expect_no_error(plotTraitDistribution(one))
  expect_no_error(plotTraitDistribution(one, type = "all"))
})

test_that("plot functions restore the graphical parameters, also after an error", {
  pdf(NULL)
  on.exit(dev.off())
  pars <- c("mfrow", "mar", "oma", "xpd")
  old <- par(pars)
  plotTraitDistribution(simu, type = "all")
  expect_equal(par(pars), old)
  plotSpatialPhylo(simu)
  expect_equal(par(pars), old)
  localPlots(simu, plotSize = 2, nPlots = 2, plot = TRUE)
  expect_equal(par(pars), old)
  expect_error(plotSpatialPhylo(simu, type = "wrong"))
  expect_equal(par(pars), old)
  broken <- simu
  broken$Output[[1]]$neutMat <- NULL
  expect_error(plotTraitDistribution(broken, type = "all"))
  expect_equal(par(pars), old)
})
