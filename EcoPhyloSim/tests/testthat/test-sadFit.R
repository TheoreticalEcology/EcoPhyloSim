# Grid of 8 x 10 cells with the abundances 40, 20, 10, 5, 2, 1, 1, 1
abundances <- c(40, 20, 10, 5, 2, 1, 1, 1)
grid <- matrix(rep(seq_along(abundances), abundances), nrow = 8)
# Whether rad.zipfbrot() warns or fails for given abundances depends on the platform, so the tests of
# warnings, infinite values and errors replace it during the test with one of these functions
zipfbrot <- vegan::rad.zipfbrot
warningFit <- function(x, ...) { warning("mock warning"); zipfbrot(x, ...) }
infiniteFit <- function(x, ...) { m <- zipfbrot(x, ...); m$coefficients[1] <- Inf; m }
# like rad.zipfbrot(), prints an error that it catches with try(); then fails
errorFit <- function(x, ...) { try(stop("mock error")); stop("mock error") }

test_that("sadFit() returns the fits of vegan", {
  fits <- sadFit(fakeSimulation(grid))
  expect_named(fits, c("result", "generation", "model", "parameter", "value", "valid"))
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
  # rad.zipfbrot() may warn on some platforms (see above), so only the other models
  expect_true(all(fits$valid[fits$model != "mandelbrot"]))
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
  expect_false(anyNA(preston$value))
  expect_true(all(fits$valid[fits$model %in% c("logseries", "lognormal", "zipf")]))
})

test_that("sadFit() marks fits with warnings, infinite values or errors and does not show them", {
  local_mocked_bindings(rad.zipfbrot = warningFit, .package = "vegan")
  expect_silent(fits <- sadFit(fakeSimulation(grid)))
  mandelbrot <- fits[fits$model == "mandelbrot", ]
  expect_false(any(mandelbrot$valid))
  m <- suppressWarnings(vegan::rad.zipfbrot(abundances))
  expect_equal(mandelbrot$value, unname(c(coef(m), AIC(m))))
  expect_true(all(fits$valid[fits$model != "mandelbrot"]))
  local_mocked_bindings(rad.zipfbrot = infiniteFit, .package = "vegan")
  fits <- sadFit(fakeSimulation(grid))
  mandelbrot <- fits[fits$model == "mandelbrot", ]
  expect_false(any(mandelbrot$valid))
  expect_equal(mandelbrot$value[1], Inf)
  local_mocked_bindings(rad.zipfbrot = errorFit, .package = "vegan")
  expect_silent(fits <- sadFit(fakeSimulation(grid)))
  mandelbrot <- fits[fits$model == "mandelbrot", ]
  expect_false(any(mandelbrot$valid))
  expect_true(all(is.na(mandelbrot$value)))
  expect_true(all(fits$valid[fits$model != "mandelbrot"]))
})

test_that("sadFit() works with several results", {
  simu <- fakeSimulation(list(grid, matrix(rep(1:2, 40), nrow = 8)))
  simu$Model$generations <- c(100, 200)
  fits <- sadFit(simu, which.result = "all")
  expect_named(fits, c("result", "generation", "model", "parameter", "value", "valid"))
  expect_equal(fits$generation, rep(c(100, 200), each = 17))
  part <- function(g) { d <- fits[fits$generation == g, ]; rownames(d) <- NULL; d }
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
  local_mocked_bindings(rad.zipfbrot = errorFit, .package = "vegan")
  simu <- fakeSimulation(grid)
  connection <- textConnection(NULL, "w")
  sink(connection, type = "message")
  sadFit(simu)
  sinkAfter <- sink.number(type = "message")
  sink(type = "message")
  close(connection)
  expect_equal(sinkAfter, as.integer(connection))
  # the error printed by rad.zipfbrot() is not shown, and option try.outFile is restored
  expect_silent(sadFit(simu))
  expect_length(capture.output(invisible(sadFit(simu)), type = "message"), 0)
  tryOutFile <- getOption("try.outFile")
  sadFit(simu)
  expect_identical(getOption("try.outFile"), tryOutFile)
  skip_if_not_installed("knitr")
  out <- knitr::knit(text = "```{r}\ninvisible(sadFit(simu))\n```", quiet = TRUE, envir = environment())
  expect_false(grepl("Error", out))
})

test_that("sadFit() and which.result with indices", {
  simu <- fakeSimulation(list(grid, matrix(rep(1:2, 40), nrow = 8)))
  simu$Model$generations <- c(100, 200)
  fits <- sadFit(simu, which.result = c(2, 1))
  expect_equal(fits$generation, rep(c(200, 100), each = 17))
})

test_that("sadFit() closes its connection, and the mock prints the error that sadFit() hides", {
  # keeps a reference to the connection, so that it is not closed by the garbage collector
  used <- NULL
  local_mocked_bindings(rad.zipfbrot = function(x, ...) { used <<- getOption("try.outFile"); stop("mock error") },
                        .package = "vegan")
  sadFit(fakeSimulation(grid))
  expect_error(isOpen(used), "invalid connection")
  local_mocked_bindings(rad.zipfbrot = errorFit, .package = "vegan")
  # precondition of the tests above: without sadFit(), the error is printed
  printed <- character()
  connection <- textConnection("printed", "w", local = TRUE)
  op <- options(try.outFile = connection)
  try(vegan::rad.zipfbrot(abundances), silent = TRUE)
  options(op)
  close(connection)
  expect_true(any(grepl("mock error", printed)))
})
