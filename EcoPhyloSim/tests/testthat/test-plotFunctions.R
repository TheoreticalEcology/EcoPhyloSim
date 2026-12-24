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

test_that("plotPhylogeneticDispersion() fills all squares, also for NA p-values and p = 1 (#195)", {
  pdf(NULL)
  on.exit(dev.off())
  cols <- list()
  local_mocked_bindings(rect = function(..., col = NULL) cols[[length(cols) + 1]] <<- col, .package = "EcoPhyloSim")
  pvalues <- list(list(list("2" = c(NA, NA), "3" = c(0.2, 0.4)), # one plot size with only NA
                       list("2" = c(1, 1), "3" = c(1, 1)),       # p = 1
                       list("2" = c(NA, NA), "3" = c(NA, NA))))  # only NA
  plotPhylogeneticDispersion(pvalues, positions = list(x = 1:3, y = 1, xname = 1:3, yname = 1, zname = 1:3))
  squares <- unlist(cols[lengths(cols) == 1])
  expect_length(squares, 3)
  expect_false(anyNA(squares))
  expect_equal(squares[3], "grey")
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
  expect_warning(plotSpatialPhylo(simu, plot = "spatial"), "deprecated") # #212
})

test_that(".imageGrid() draws x (columns) horizontally in the aspect ratio of the grid (#211)", {
  pdf(NULL, width = 7, height = 7)
  on.exit(dev.off())
  EcoPhyloSim:::.imageGrid(matrix(1:300, nrow = 10, ncol = 30))
  usr <- par("usr")
  expect_equal(usr[1:2], c(0.5, 30.5))
  expect_equal(diff(usr[1:2]) / diff(usr[3:4]), par("pin")[1] / par("pin")[2])
})

test_that("plotPhylogeneticDispersion() takes the data frames of phylogeneticDispersion() (#204)", {
  pdf(NULL)
  on.exit(dev.off())
  frame <- function(p2, p3, gen = 100) data.frame(generation = gen, plotSize = rep(c(2, 3), each = 2), p = as.numeric(c(p2, p3)))
  frames <- list(frame(c(NA, NA), c(0.2, 0.4)), frame(c(1, 1), c(1, 1)), frame(c(NA, NA), c(NA, NA)))
  nested <- list(list(list("2" = c(NA_real_, NA_real_), "3" = c(0.2, 0.4)), list("2" = c(1, 1), "3" = c(1, 1)),
                      list("2" = c(NA_real_, NA_real_), "3" = c(NA_real_, NA_real_))))
  expect_equal(EcoPhyloSim:::.pvaluesFromFrames(frames), nested, ignore_attr = TRUE)
  # two generations, plot sizes given in any order
  two <- lapply(frames, function(d) rbind(d[c(3, 4, 1, 2), ], transform(d, generation = 200)))
  expect_length(EcoPhyloSim:::.pvaluesFromFrames(two), 2)
  expect_equal(EcoPhyloSim:::.pvaluesFromFrames(two)[[1]], nested[[1]], ignore_attr = TRUE)
  # generations in increasing order, also if given in decreasing order
  later <- lapply(frames, function(d) transform(d, p = 0.9, generation = 200))
  mixed <- Map(rbind, later, frames)
  expect_equal(EcoPhyloSim:::.pvaluesFromFrames(mixed)[[1]], nested[[1]], ignore_attr = TRUE)
  expect_equal(EcoPhyloSim:::.pvaluesFromFrames(mixed)[[2]][[1]][["2"]], c(0.9, 0.9))
  positions <- list(x = 1:3, y = 1, xname = 1:3, yname = 1, zname = 1:3)
  expect_silent(plotPhylogeneticDispersion(frames, positions = positions))
  expect_error(plotPhylogeneticDispersion(list(frames[[1]], frames[[2]][1:2, ], frames[[3]]), positions = positions), "same plot sizes")
  expect_error(EcoPhyloSim:::.pvaluesFromFrames(list(data.frame(p = 1))), "data frames of phylogeneticDispersion")
  expect_warning(plotPhylogeneticDispersion(frames, positions = positions, xmin = 0), "xmin and ymin are deprecated")
  expect_warning(plotPhylogeneticDispersion(frames, positions = positions, ymin = 0), "xmin and ymin are deprecated")
  expect_error(plotPhylogeneticDispersion(frames[[1]], positions = positions), "one data frame per simulation")
  expect_error(EcoPhyloSim:::.pvaluesFromFrames(list(frames[[1]], two[[2]])), "same generations")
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
  positions <- list(x = 1, y = 1, xname = 1, yname = 1, zname = 1)
  pvalues <- list(list(list("2" = 0.5, "3" = 0.5)))
  expect_null(plotPhylogeneticDispersion(pvalues, positions = positions))
  expect_equal(par(pars), old)
  expect_error(plotPhylogeneticDispersion(pvalues, positions = positions, xmax = NA))
  expect_equal(par(pars), old)
  expect_error(plotPhylogeneticDispersion(pvalues, positions = positions, which.result = 2), "which.result")
  expect_error(plotPhylogeneticDispersion(pvalues, positions = positions, means = 2), "means")
  broken <- simu
  broken$Output[[1]]$neutMat <- NULL
  expect_error(plotTraitDistribution(broken, type = "all"))
  expect_equal(par(pars), old)
})
