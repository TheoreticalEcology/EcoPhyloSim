# Simulation of 10 x 10 cells with given trait matrices
traitSimulation <- function(envTrait, compTrait, neutralTrait) {
  structure(list(Model = list(x = 10, y = 10, generations = 100),
                 Output = list(gen100 = list(specMat = matrix(rep(1:4, 25), 10), traitMat = envTrait,
                                             compMat = compTrait, neutMat = neutralTrait))),
            class = c("EcoPhyloSim", "PhyloSim"))
}
gradient <- matrix(rep(1:10, 10), 10)          # changes along the columns: similar values within plots
checkerboard <- (row(gradient) + col(gradient)) %% 2 # alternating 0 and 1: different values within plots
noise <- matrix(sin(1:100 * 7.3), 10) # irregular values, different from its transpose

test_that("traitDispersion() compares the standard deviation in plots with random individuals (#205)", {
  simu <- traitSimulation(gradient, checkerboard, noise)
  set.seed(1)
  out <- traitDispersion(simu, plotSize = 2, nPlots = 5, nRep = 99)
  expect_named(out, c("result", "generation", "plotSize", "trait", "plot", "x", "y", "value", "nullMean", "nullSd",
                      "ses", "p"))
  expect_equal(out$trait, rep(c("envTrait", "compTrait", "neutralTrait"), each = 5))
  expect_equal(unique(out$result), "gen100")
  # the plots of localPlots(), drawn first, and the null communities
  set.seed(1)
  cells <- matrix(1:100, 10)
  lp <- localPlots(list(Output = list(list(specMat = cells, envMat = cells, compMat = cells))), plotSize = 2, nPlots = 5)
  null <- replicate(99, sample.int(100, 4))
  for (trait in list(list("envTrait", gradient), list("compTrait", checkerboard), list("neutralTrait", noise))) {
    rows <- out$trait == trait[[1]]
    m <- trait[[2]]
    value <- vapply(lp$subPlots, function(s) sd(m[c(s)]), numeric(1))
    nullValues <- apply(null, 2, function(i) sd(m[i]))
    expect_equal(out$value[rows], value)
    expect_equal(out$x[rows], vapply(lp$positions, `[`, numeric(1), 1))
    expect_equal(out$y[rows], vapply(lp$positions, `[`, numeric(1), 2))
    expect_equal(out$plot[rows], 1:5)
    expect_equal(out$nullMean[rows], rep(mean(nullValues), 5))
    expect_equal(out$nullSd[rows], rep(sd(nullValues), 5))
    expect_equal(out$ses[rows], (value - mean(nullValues)) / sd(nullValues))
    expect_equal(out$p[rows], vapply(value, function(v) (1 + sum(nullValues <= v)) / 100, numeric(1)))
  }
  # similar values within plots are clustered, alternating values overdispersed
  expect_true(all(out$p[out$trait == "envTrait"] < 0.05))
  expect_true(all(out$p[out$trait == "compTrait"] > 0.9))
})

test_that("traitDispersion() with a plot of the whole grid and with several results (#205)", {
  # all cells: the null communities are the same individuals, so ses and p are NA
  out <- traitDispersion(traitSimulation(gradient, checkerboard, noise), plotSize = 10, nPlots = 1, nRep = 9)
  expect_equal(out$value, c(sd(c(gradient)), sd(c(checkerboard)), sd(c(noise))))
  expect_identical(out$nullSd, c(0, 0, 0))
  expect_true(all(is.na(out$ses)))
  expect_true(all(is.na(out$p)))
  simu <- traitSimulation(gradient, checkerboard, noise)
  simu$Output$gen200 <- simu$Output$gen100
  simu$Model$generations <- c(100, 200)
  out <- traitDispersion(simu, which.result = "all", plotSize = 3, nPlots = 2, nRep = 9)
  expect_equal(out$generation, rep(c(100, 200), each = 6))
  expect_equal(out$result, rep(c("gen100", "gen200"), each = 6))
  expect_equal(out$plotSize, rep(3, 12))
})

test_that("traitDispersion() is NA without traits and checks its arguments (#205)", {
  neutral <- NeutralMod(x = 10, y = 10, generations = 50, seed = 1, progress = FALSE)
  out <- traitDispersion(neutral, plotSize = 3, nPlots = 2, nRep = 5)
  expect_equal(nrow(out), 6)
  expect_true(all(is.na(out[c("value", "nullMean", "nullSd", "ses", "p")])))
  simu <- traitSimulation(gradient, checkerboard, noise)
  expect_error(traitDispersion(list(simu)), "EcoPhyloSim object")
  expect_error(traitDispersion(simu, plotSize = 1), "plotSize")
  expect_error(traitDispersion(simu, plotSize = 11), "plotSize")
  expect_error(traitDispersion(simu, nRep = 1), "nRep")
  expect_error(traitDispersion(simu, nPlots = 0), "nPlots")
})

test_that(".sameValues() treats values that differ by rounding as equal (#205)", {
  # the standard deviations of the same individuals in another order differ by rounding on macOS
  expect_true(.sameValues(c(0.3, 0.3 + 1e-16, 0.3 - 1e-16)))
  expect_true(.sameValues(c(1e5, 1e5 * (1 + 1e-15))))
  expect_true(.sameValues(c(0, 0, 0)))
  expect_true(.sameValues(c(0.3, NA)))
  expect_false(.sameValues(c(0.3, 0.30001)))
  expect_false(.sameValues(c(0, 1e-12)))
})
