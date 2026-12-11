# Grid of 8 x 10 cells with the abundances 40, 20, 10, 5, 2, 1, 1, 1
abundances <- c(40, 20, 10, 5, 2, 1, 1, 1)
grid <- matrix(rep(seq_along(abundances), abundances), nrow = 8)
# Grid with the abundances of the example of sadFit(); rad.zipfbrot() warns for them
warningAbundances <- c(347, 195, 161, 154, 17, 12, 11, 1, 1, 1)
warningGrid <- matrix(rep(seq_along(warningAbundances), warningAbundances), nrow = 30)

test_that("sadFit() returns the fits of vegan", {
  fits <- sadFit(fakeSimulation(grid))
  expect_named(fits, c("model", "parameter", "value", "valid"))
  expect_equal(unique(fits$model), c("logseries", "prestonLognormal", "brokenstick", "preemption",
                                     "lognormal", "zipf", "mandelbrot"))
  expect_equal(nrow(fits), 17)
  expect_equal(fits$parameter[fits$model == "logseries"], "alpha")
  expect_equal(fits$value[fits$model == "logseries"], vegan::fisherfit(abundances)$estimate)
  expect_equal(fits$parameter[fits$model == "prestonLognormal"], names(coef(vegan::prestondistr(abundances))))
  expect_equal(fits$value[fits$model == "prestonLognormal"], unname(coef(vegan::prestondistr(abundances))))
  rad <- vegan::radfit(abundances)
  expect_equal(fits$value[fits$parameter == "AIC"], unname(sapply(rad$models, AIC)))
  radModels <- c(preemption = "Preemption", lognormal = "Lognormal", zipf = "Zipf", mandelbrot = "Mandelbrot")
  for (m in names(radModels)) {
    rows <- fits$model == m & fits$parameter != "AIC"
    expect_equal(fits$parameter[rows], names(coef(rad$models[[radModels[m]]])))
    expect_equal(fits$value[rows], unname(coef(rad$models[[radModels[m]]])))
  }
  expect_true(all(fits$valid))
  # the species labels and their order in the grid do not matter
  expect_equal(sadFit(fakeSimulation(matrix(rev(c(grid)) + 100, nrow = 10))), fits)
})

test_that("sadFit() marks failed fits", {
  # one species: only the broken stick model (without parameters) is valid
  fits <- sadFit(fakeSimulation(matrix(1, 4, 4)))
  expect_equal(fits$valid, fits$model == "brokenstick")
  preston <- fits[fits$model == "prestonLognormal", ]
  expect_true(all(is.na(preston$value)))
  # equal abundances: Preston's lognormal fails
  fits <- sadFit(fakeSimulation(matrix(1:4, 4, 4)))
  expect_false(any(fits$valid[fits$model == "prestonLognormal"]))
  # as many parameters as species: values are kept, valid is FALSE
  fits <- sadFit(fakeSimulation(matrix(rep(1:3, c(98, 1, 1)), 10, 10)))
  preston <- fits[fits$model == "prestonLognormal", ]
  expect_false(any(preston$valid))
  expect_true(all(is.finite(preston$value)))
  expect_true(all(fits$valid[fits$model %in% c("logseries", "lognormal", "zipf")]))
})

test_that("sadFit() marks fits with warnings and does not show them", {
  expect_warning(vegan::rad.zipfbrot(warningAbundances))
  expect_silent(fits <- sadFit(fakeSimulation(warningGrid)))
  mandelbrot <- fits[fits$model == "mandelbrot", ]
  expect_false(any(mandelbrot$valid))
  expect_false(anyNA(mandelbrot$value))
  expect_true(all(fits$valid[fits$model != "mandelbrot"]))
  # rad.zipfbrot() prints an error that it catches
  expect_silent(fits <- sadFit(fakeSimulation(matrix(rep(1:3, c(500, 499, 1)), 20, 50))))
  expect_true(all(is.na(fits$value[fits$model == "mandelbrot"])))
})

test_that("sadFit() works with several results", {
  simu <- fakeSimulation(list(grid, matrix(rep(1:2, 40), nrow = 8)))
  simu$Model$generations <- c(100, 200)
  fits <- sadFit(simu, which.result = "all")
  expect_named(fits, c("generation", "model", "parameter", "value", "valid"))
  expect_equal(fits$generation, rep(c(100, 200), each = 17))
  part <- function(g) { d <- fits[fits$generation == g, -1]; rownames(d) <- NULL; d }
  expect_equal(part(100), sadFit(simu, which.result = 1))
  expect_equal(sadFit(simu), sadFit(simu, which.result = 2))
  expect_equal(part(200), sadFit(simu))
})

test_that("sadFit() works with a simulation of NeutralMod()", {
  simu <- NeutralMod(x = 10, y = 10, generations = 50, seed = 1)
  expect_equal(nrow(sadFit(simu)), 17)
})

test_that("sadFit() checks its arguments", {
  simu <- fakeSimulation(grid)
  expect_error(sadFit(list(simu)), "EcoPhyloSim object")
  expect_error(sadFit(simu, which.result = 2))
})

test_that("sadFit() keeps a message sink and prints nothing under knitr", {
  simu <- fakeSimulation(matrix(rep(1:3, c(500, 499, 1)), 20, 50))
  connection <- textConnection(NULL, "w")
  sink(connection, type = "message")
  sadFit(simu)
  sinkAfter <- sink.number(type = "message")
  sink(type = "message")
  close(connection)
  expect_equal(sinkAfter, as.integer(connection))
  # the error printed by rad.zipfbrot() is not shown, and option try.outFile is restored
  expect_silent(sadFit(simu))
  tryOutFile <- getOption("try.outFile")
  sadFit(simu)
  expect_identical(getOption("try.outFile"), tryOutFile)
  skip_if_not_installed("knitr")
  out <- knitr::knit(text = "```{r}\ninvisible(sadFit(simu))\n```", quiet = TRUE, envir = environment())
  expect_false(grepl("Error", out))
})

test_that("sadFit() marks fits with a warning but finite values", {
  warned <- c(13, 13, 15, 15, 16, 16, 17, 18, 18, 18, 18, 21, 23)
  expect_warning(m <- vegan::rad.zipfbrot(warned))
  expect_true(all(is.finite(coef(m))))
  fits <- sadFit(fakeSimulation(matrix(rep(seq_along(warned), warned), 13, 17)))
  mandelbrot <- fits[fits$model == "mandelbrot", ]
  expect_false(any(mandelbrot$valid))
  expect_equal(mandelbrot$value, unname(c(coef(m), AIC(m))))
})

test_that("sadFit() and which.result with indices", {
  simu <- fakeSimulation(list(grid, matrix(rep(1:2, 40), nrow = 8)))
  simu$Model$generations <- c(100, 200)
  fits <- sadFit(simu, which.result = c(2, 1))
  expect_equal(fits$generation, rep(c(200, 100), each = 17))
})

test_that("sadFit() closes its connection, and vegan prints the error that sadFit() hides", {
  simu <- fakeSimulation(matrix(rep(1:3, c(500, 499, 1)), 20, 50))
  connections <- nrow(showConnections())
  sadFit(simu)
  expect_equal(nrow(showConnections()), connections)
  # precondition of the tests above: rad.zipfbrot() prints an error for these abundances
  printed <- character()
  connection <- textConnection("printed", "w", local = TRUE)
  op <- options(try.outFile = connection)
  invisible(vegan::rad.zipfbrot(c(500, 499, 1)))
  options(op)
  close(connection)
  expect_true(any(grepl("Error", printed)))
})
