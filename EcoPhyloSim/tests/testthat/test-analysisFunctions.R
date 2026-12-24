# Analysis functions on hand-built species matrices (no simulation)

m <- matrix(c(1, 1, 1, 2,
              2, 3, 1, 1,
              4, 1, 2, 1), nrow = 3, byrow = TRUE) # abundances: species 1: 7, 2: 3, 3: 1, 4: 1
fake <- fakeSimulation(list(matrix(1, 3, 4), m))

test_that("specRich counts the species of the selected result", {
  expect_equal(specRich(fake), 4)
  expect_equal(specRich(fake, which.result = 1), 1)
})

test_that("rac ranks species by abundance", {
  pdf(NULL)
  on.exit(dev.off())
  out <- rac(fake)
  expect_equal(out$Rank, 1:4)
  expect_equal(out$Abundance, c(7, 3, 1, 1))
  expect_equal(as.character(out$Species[1:2]), c("1", "2"))
  expect_equal(rac(fake, which.result = 1)$Abundance, 12)
  expect_error(rac(fake, which.result = "all", type = "bar"), "single result")
  expect_error(rac(fake, which.result = 3), "which.result") # #212: checked against the number of results
  expect_error(specRich(fake, which.result = "all"), "which.result")
  expect_warning(old <- rac(fake, plot = "bar"), "deprecated")
  expect_equal(old, rac(fake, type = "bar"))
  expect_error(rac(fake, plot = "bar", type = "line"), "not in 'plot'")
  expect_equal(rac(fake, plot = FALSE), out)
  all <- rac(fake, which.result = "all", plot = FALSE) # #212: data also for several results
  expect_equal(all$generation, c(1, 2, 2, 2, 2))
  last <- all[all$generation == 2, ]
  rownames(last) <- NULL
  expect_equal(last, out)
  # #202: result and generation are the first columns, also for a single result
  expect_equal(names(out)[1:2], c("result", "generation"))
  expect_equal(unique(out$result), "gen2")
  expect_equal(unique(out$generation), 2)
})

test_that("sac counts every cell as a new species if all cells differ", {
  sq <- fakeSimulation(matrix(1:16, 4, 4)) # every cell a different species
  out <- sac(sq, plotSize = 1:4, plot = FALSE)
  expect_equal(names(out), c("result", "generation", "size", "sr.Mean", "sr.UpperCI", "sr.LowerCI")) # #202
  expect_equal(out$generation, rep(1, 4))
  expect_equal(out$size, (1:4)^2)
  expect_equal(out$sr.Mean, (1:4)^2)
  out <- sac(fakeSimulation(matrix(1:24, 4, 6)), plot = FALSE) # default sizes up to the shorter side (#151)
  expect_equal(out$size, (2:4)^2)
  expect_equal(out$sr.Mean, out$size)
})

test_that("sac plots several results that do not start with the first", {
  pdf(NULL)
  on.exit(dev.off())
  multi <- fakeSimulation(list(matrix(1, 4, 4), matrix(1:16, 4, 4), matrix(1:16, 4, 4)))
  out <- sac(multi, which.result = 2:3, plotSize = 1:2) # data also for several results (#212)
  expect_equal(out$generation, c(2, 2, 3, 3))
  expect_equal(out$result, c("gen2", "gen2", "gen3", "gen3"))
  expect_equal(out$sr.Mean, c(1, 4, 1, 4))
})

test_that("es gives one species for one individual and increases with specRate", {
  expect_equal(expectedRichness(1, 1), 1) # a single individual is a single species
  expect_equal(expectedRichness(0, 3), 1)
  expect_equal(expectedRichness(9, 3), 9) # every birth is a new species
  expect_error(expectedRichness(10, 3)) # more new species than cells
  expect_gt(expectedRichness(2, 10), expectedRichness(1, 10))
  theta <- 2 * 8 / 7 # specRate * (J - 1) / (J - specRate), #124
  expect_equal(expectedRichness(2, 3), sum(theta / (theta + 0:8)))
  expect_equal(expectedRichness(2, c(3, 3)), expectedRichness(2, 3))
})

test_that("the bundled simulations have the classes of version 0.3.3", {
  for (simu in list(simu.envcom.local, simu.neutral.local, simu.neutral.global)) {
    expect_s3_class(simu, c("EcoPhyloSim", "PhyloSim"), exact = TRUE) # #128, #212
    expect_named(simu$Output, "gen10000")
  }
})

# The columns result and generation of sadFit(), spatialAggregation() and traitSignal(), added by
# the internal helper .perResult() (section 2 of #212)
resultGrid <- matrix(rep(1:4, c(40, 20, 15, 5)), nrow = 8)
resultFunctions <- list(sadFit = sadFit, spatialAggregation = spatialAggregation,
                        traitSignal = function(simu, ...) traitSignal(simu, ..., nRep = 9),
                        calculateSummaryStatistics = function(simu, ...)
                          calculateSummaryStatistics(simu, ..., statistics = "richness"))

test_that("result and generation are the first columns, also for one result", {
  one <- fakeSimulation(resultGrid)
  several <- fakeSimulation(list(resultGrid, resultGrid))
  several$Model$generations <- c(10, 1e5)
  for (f in resultFunctions) {
    out <- rbind(f(one), f(several, which.result = "all"))
    expect_equal(names(out)[1:2], c("result", "generation"))
    # without names of the results, as runSimulation() names them (not "gen1e+05")
    expect_equal(unique(out$result), c("gen1", "gen10", "gen100000"))
    expect_equal(unique(out$generation), c(1, 10, 1e5))
  }
})

test_that("result holds the names of the results in their selected order", {
  simu <- fakeSimulation(list(resultGrid, resultGrid))
  simu$Model$generations <- c(10, 20)
  names(simu$Output) <- c("a", "b")
  for (f in resultFunctions) {
    expect_equal(unique(f(simu, which.result = "all")$result), c("a", "b"))
    reversed <- f(simu, which.result = c(2, 1))
    expect_equal(unique(reversed$result), c("b", "a"))
    expect_equal(unique(reversed$generation), c(20, 10))
    expect_equal(unique(f(simu)$result), "b")
  }
})
