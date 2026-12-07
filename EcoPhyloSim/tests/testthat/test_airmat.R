# fixes #122 (airmat was read with the wrong index when x != y)
test_that("envLayers is used cell by cell also for non-square grids", {
  for (xy in list(c(20, 30), c(30, 20))) {
    x <- xy[1]; y <- xy[2]
    air <- matrix(seq(0.01, 0.99, length.out = x * y), nrow = y, ncol = x)
    p <- createCompletePar(x = x, y = y, generations = 100, environment = 0.5, envLayers = air,
                             specRate = 1, convertToBinaryTree = FALSE, seed = 1)
    env <- suppressWarnings(runSimulation(p))$Output[[1]]$envMat
    expect_equal(env, air)
  }
})

test_that("the default environment stays in [0, 1] for odd and even x (#142)", {
  for (x in 5:6) {
    p <- createCompletePar(x = x, y = 2, generations = 1, environment = 0.5, seed = 1)
    env <- suppressWarnings(runSimulation(p))$Output[[1]]$envMat
    expect_equal(env[1, ], 1 - abs(2 * (0:(x - 1)) / x - 1))
    expect_equal(env[2, ], env[1, ])
  }
})

test_that("airmat still works, and lists and arrays of layers are rejected (#111, #185)", {
  air <- matrix(0.3, 10, 10)
  expect_warning(p <- createCompletePar(x = 10, y = 10, airmat = air), "deprecated")
  expect_equal(p$envLayers, air)
  expect_error(createCompletePar(x = 10, y = 10, envLayers = list(air, air)), "issues/185")
  expect_error(createCompletePar(x = 10, y = 10, envLayers = array(0.3, c(10, 10, 2))), "issues/185")
  # parameter lists created before version 0.3.3
  old <- createCompletePar(x = 10, y = 10, envLayers = air, generations = 2, seed = 1)
  old$airmatR <- as.numeric(old$envLayers); old$envLayers <- NULL; old$soilmatR <- 1
  expect_equal(suppressWarnings(runSimulation(old))$Output[[1]]$envMat, air)
})
