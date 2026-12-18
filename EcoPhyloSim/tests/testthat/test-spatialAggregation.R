test_that("spatialAggregation gives the known values of simple grids (#205)", {
  one <- spatialAggregation(fakeSimulation(matrix(1, 4, 4)))
  expect_equal(one$distance, c(1L, 2L))
  expect_equal(one$sameSpecies, c(1, 1))
  expect_equal(one$expected, c(1, 1))

  checker <- spatialAggregation(fakeSimulation(outer(1:4, 1:4, function(i, j) (i + j) %% 2 + 1)))
  expect_equal(checker$sameSpecies, c(0, 1))
  expect_equal(checker$expected, rep(2 * 8 * 7 / (16 * 15), 2))

  stripes <- spatialAggregation(fakeSimulation(matrix(rep(1:2, each = 4), 4, 4)), distances = 1)
  expect_equal(stripes$sameSpecies, 0.5) # same species along columns, different along rows

  # non-square grid (4 rows, 5 columns) whose first and last columns hold the same species:
  # at distance 1, 1 of 5 pairs along a row is the same only because the grid is a torus
  m <- matrix(c(1, 2, 3, 4, 1), 4, 5, byrow = TRUE)
  wrap <- spatialAggregation(fakeSimulation(m))
  expect_equal(wrap$distance, c(1L, 2L))
  expect_equal(spatialAggregation(fakeSimulation(m), distances = c(2, 1))$sameSpecies, rev(wrap$sameSpecies))
  expect_equal(wrap$sameSpecies, c((1 + 1 / 5) / 2, (1 + 0) / 2))
  expect_equal(wrap$expected, rep((8 * 7 + 3 * 4 * 3) / (20 * 19), 2))
  expect_equal(spatialAggregation(fakeSimulation(t(m)))$sameSpecies, wrap$sameSpecies)
})

test_that("spatialAggregation equals conspecificNeighbors and the indicator of the model behavior pipeline (#205)", {
  simu <- quietSimulation(x = 30, y = 30, dispersal = 1, generations = 300, seed = 1)
  agg <- spatialAggregation(simu)
  expect_equal(agg$distance, c(1L, 2L, 4L, 8L, 15L))
  expect_equal(agg$sameSpecies[1], calculateSummaryStatistics(simu, statistics = "conspecificNeighbors")$conspecificNeighbors)
  # distanceDecay() of data-raw/model-behavior/indicators.R
  m <- simu$Output[[1]]$specMat
  shift <- function(m, dr, dc) m[(seq_len(nrow(m)) + dr - 1) %% nrow(m) + 1, (seq_len(ncol(m)) + dc - 1) %% ncol(m) + 1]
  old <- sapply(agg$distance, function(d) mean(c(m == shift(m, d, 0), m == shift(m, 0, d))))
  expect_equal(agg$sameSpecies, old)
  # local dispersal: aggregated at short distances
  expect_gt(agg$sameSpecies[1], agg$expected[1])
})

test_that("expected is the mean of sameSpecies over random placements (#205)", {
  simu <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 300, seed = 2)
  m <- simu$Output[[1]]$specMat
  set.seed(1)
  shuffled <- replicate(200, {
    simu$Output[[1]]$specMat <- matrix(sample(m), nrow(m))
    spatialAggregation(simu)$sameSpecies
  })
  expected <- spatialAggregation(simu)$expected
  expect_equal(rowMeans(shuffled), expected, tolerance = 0.02)
})

test_that("spatialAggregation handles several results and checks its arguments (#205)", {
  simu <- quietSimulation(x = 30, y = 30, dispersal = 1, generations = c(100, 200), seed = 1)
  all <- spatialAggregation(simu, which.result = "all")
  expect_equal(names(all), c("result", "generation", "distance", "sameSpecies", "expected"))
  expect_equal(all$generation, rep(c(100, 200), each = 5))
  expect_equal(all$result, rep(c("gen100", "gen200"), each = 5))
  expect_equal(all$distance, rep(c(1L, 2L, 4L, 8L, 15L), 2))
  expect_equal(all[all$generation == 100, ], spatialAggregation(simu, which.result = 1), ignore_attr = TRUE)
  expect_equal(spatialAggregation(simu, which.result = c(1, 2)), all)
  reversed <- spatialAggregation(simu, which.result = c(2, 1))
  expect_equal(reversed$generation, rep(c(200, 100), each = 5))
  expect_equal(reversed$result, rep(c("gen200", "gen100"), each = 5))
  expect_equal(names(spatialAggregation(simu)), c("result", "generation", "distance", "sameSpecies", "expected"))
  expect_equal(spatialAggregation(simu), spatialAggregation(simu, which.result = 2))
  expect_equal(spatialAggregation(fakeSimulation(matrix(1, 32, 40)))$distance, c(1L, 2L, 4L, 8L, 16L)) # limit is a power of 2
  expect_equal(spatialAggregation(fakeSimulation(matrix(1, 3, 3)))$distance, 1L)

  expect_error(spatialAggregation(simu, distances = 16), "<= 15")
  expect_error(spatialAggregation(simu, distances = c(1, 1)), "duplicated")
  expect_error(spatialAggregation(simu, distances = 0), ">= 1")
  expect_error(spatialAggregation(simu, distances = 1.5), "integerish")
  expect_error(spatialAggregation(simu, which.result = 3))
  expect_error(spatialAggregation(list(simu)), "EcoPhyloSim object")
  expect_error(spatialAggregation(fakeSimulation(matrix(1, 1, 5))), "at least 2 cells")
})
