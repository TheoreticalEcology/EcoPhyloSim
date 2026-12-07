# Burn-in with other trait parameters (#133)

simHash <- function(simu) lapply(simu$Output, function(o) o[c("specMat", "compMat", "traitMat", "phyloTXT")])

test_that("a burn-in with the target values gives the same results as no burn-in", {
  base <- quietSimulation(x = 20, y = 20, dispersal = 1, negativeDD = 1, generations = c(50, 120), seed = 3, specRate = 2)
  for (g in c(30, 50, 80)) { # inside the first step, at a census, inside the second step
    b <- quietSimulation(x = 20, y = 20, dispersal = 1, negativeDD = 1, generations = c(50, 120), seed = 3, specRate = 2,
                         burnIn = list(generations = g, traitEvolution = 0.01))
    expect_identical(simHash(b), simHash(base))
  }
})

test_that("the trait parameters switch at the end of the burn-in", {
  # trait change only during the burn-in: afterwards only the pull to the species mean, which keeps species means
  t <- suppressWarnings(quietSimulation(x = 20, y = 20, generations = c(60, 300), seed = 1, specRate = 0, traitEvolution = 0,
                                        burnIn = list(generations = 60, traitEvolution = 0.05))) # one species
  o1 <- t$Output[[1]]; o2 <- t$Output[[2]]
  expect_gt(sd(c(o1$compMat)), 0.01)
  expect_lt(max(tapply(c(o2$compMat), c(o2$specMat), sd), na.rm = TRUE), 1e-6)
})

test_that("the burn-in values apply exactly until the end of the burn-in", {
  # censuses up to the end of the burn-in equal a run with the burn-in values throughout
  args <- list(x = 20, y = 20, dispersal = 1, negativeDD = 1, seed = 4, specRate = 2)
  bIn <- list(traitSpeciationJump = 0.3, traitEvolution = 0.05, traitPull = 0.5)
  b <- do.call(quietSimulation, c(args, list(generations = c(20, 60, 61, 100), burnIn = c(list(generations = 60), bIn))))
  full <- do.call(quietSimulation, c(args, list(generations = c(20, 60, 61, 100)), bIn))
  base <- do.call(quietSimulation, c(args, list(generations = c(20, 60, 61, 100))))
  expect_identical(simHash(b)[1:2], simHash(full)[1:2])
  expect_false(identical(simHash(b)[[3]], simHash(full)[[3]])) # target values from generation 61 on
  expect_false(identical(simHash(b)[[4]], simHash(base)[[4]]))
})

test_that("the target traitPull and traitSpeciationJump apply after the burn-in", {
  # without random trait change and with full pull, all individuals equal their species mean after the burn-in
  p <- suppressWarnings(quietSimulation(x = 20, y = 20, generations = c(60, 120), seed = 1, specRate = 0, traitEvolution = 0,
                                        traitPull = 1, burnIn = list(generations = 60, traitPull = 0,
                                                                     traitEvolution = 0.05))) # one species
  expect_gt(sd(c(p$Output[[1]]$compMat)), 0.01)
  expect_lt(sd(c(p$Output[[2]]$compMat)), 1e-6)
  # a jump only during the burn-in: species arising afterwards keep the traits of their founders
  args <- list(x = 20, y = 20, dispersal = 1, seed = 5, specRate = 2, generations = c(30, 200))
  j <- do.call(quietSimulation, c(args, list(burnIn = list(generations = 30, traitSpeciationJump = 0.5))))
  full <- do.call(quietSimulation, c(args, list(traitSpeciationJump = 0.5)))
  expect_identical(simHash(j)[1], simHash(full)[1])
  expect_false(identical(simHash(j)[[2]], simHash(full)[[2]]))
})

test_that("burn-in runs are reproducible from $Model", {
  a <- quietSimulation(x = 20, y = 20, generations = 100, seed = 2, burnIn = list(generations = 50, traitEvolution = 0.05))
  b <- NULL
  invisible(capture.output(b <- runSimulation(a$Model)))
  expect_identical(simHash(a), simHash(b))
  expect_false(identical(simHash(a), simHash(quietSimulation(x = 20, y = 20, generations = 100, seed = 2))))
})

test_that("checkPar() checks burnIn", {
  expect_error(createCompletePar(burnIn = list(traitEvolution = 0.05)), "burnIn$generations", fixed = TRUE)
  expect_warning(p <- createCompletePar(burnIn = list(runs = 10, traitEvolution = 0.05)), "deprecated") # #212
  expect_equal(p$burnIn, list(generations = 10, traitEvolution = 0.05))
  expect_error(createCompletePar(burnIn = list(generations = 0, traitEvolution = 0.05)), "burnIn$generations", fixed = TRUE)
  expect_error(createCompletePar(burnIn = 1000), "burnIn")
  # parameter lists stored by runPhylosimAnalysis() have "NULL" for NULL
  expect_null(createCompletePar(burnIn = "NULL")$burnIn)
  expect_error(createCompletePar(burnIn = list(generations = 10, specRate = 2)), "burnIn")
  expect_error(createCompletePar(burnIn = list(generations = 10, traitEvolution = 2)), "burnIn$traitEvolution", fixed = TRUE)
  expect_message(createCompletePar(generations = 100, burnIn = list(generations = 100, traitEvolution = 0.05)), "never used")
  expect_message(createCompletePar(burnIn = list(generations = 10, traitEvolution = NULL)), "no effect")
  # messages about the target values are given once
  expect_equal(length(testthat::capture_messages(createCompletePar(environment = 1, nicheWidth = 0.001,
                                                                   burnIn = list(generations = 10, traitPull = 0.5)))), 1)
})
