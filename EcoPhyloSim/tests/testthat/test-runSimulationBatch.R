test_that("runSimulationBatch() with a data frame returns parameters, seeds and statistics (#206)", {
  prior <- data.frame(specRate = c(1, 2, 3))
  fixed <- list(x = 10, y = 10, generations = 20)
  set.seed(1)
  ref <- runSimulationBatch(prior, fixed, statistics = "descriptive", progress = FALSE)
  expect_equal(nrow(ref), 3)
  expect_equal(names(ref)[1:5], c("specRate", "seed", "error", "result", "generation"))
  expect_type(ref$seed, "integer")
  expect_equal(ref$specRate, prior$specRate)
  expect_true(all(is.na(ref$error)))
  # reproducible with set.seed(), and each row can be rerun with its seed
  set.seed(1)
  expect_identical(runSimulationBatch(prior, fixed, statistics = "descriptive", progress = FALSE), ref)
  simu <- runSimulation(createCompletePar(x = 10, y = 10, generations = 20, specRate = 2, seed = ref$seed[2]),
                        progress = FALSE)
  expect_equal(ref$richness[2], specRich(simu))
  # several results give one row per simulation and result
  two <- runSimulationBatch(prior[1:2, , drop = FALSE], list(x = 10, y = 10, generations = c(10, 20)),
                            statistics = "richness", which.result = "all", progress = FALSE)
  expect_equal(two$specRate, c(1, 1, 2, 2))
  expect_equal(two$generation, c(10, 20, 10, 20))
  expect_error(runSimulationBatch(prior, list(specRate = 1), statistics = "richness"), "both")
})

test_that("runSimulationBatch() with a function as statistics handles failures with onError (#206)", {
  prior <- data.frame(specRate = c(1, 2, 3))
  fixed <- list(x = 10, y = 10, generations = 20)
  stat <- function(simu) {
    if (simu$Model$specRate == 2) stop("failed")
    c(S = specRich(simu))
  }
  expect_warning(own <- runSimulationBatch(prior, fixed, statistics = stat, onError = "NA", progress = FALSE),
                 "1 of 3 simulations failed")
  expect_equal(is.na(own$S), c(FALSE, TRUE, FALSE))
  expect_match(own$error[2], "failed")
  expect_error(runSimulationBatch(prior, fixed, statistics = stat, progress = FALSE), "failed")
})

test_that("runSimulationBatch() with a list returns a table with simulation and scenario (#206)", {
  pars <- lapply(1:2, function(s) createCompletePar(x = 10, y = 10, generations = 20, seed = s,
                                                    scenario = paste0("s", s)))
  out <- runSimulationBatch(pars, statistics = "descriptive", progress = FALSE)
  expect_s3_class(out, "data.frame")
  expect_equal(out$simulation, 1:2)
  expect_equal(out$scenario, c("s1", "s2"))
  expect_equal(out$seed, 1:2)
  expect_error(runSimulationBatch(pars, fixed = list(x = 20)), "data frame")
  # keepSimulations also returns the simulations
  both <- runSimulationBatch(pars, statistics = "richness", keepSimulations = TRUE, progress = FALSE)
  expect_named(both, c("table", "simulations"))
  expect_s3_class(both$simulations, "EcoPhyloSimList")
  expect_named(both$simulations, c("s1", "s2"))
  expect_equal(both$table$richness, out$richness)
  expect_identical(both$simulations[[2]]$Output, runSimulation(pars[[2]], progress = FALSE)$Output)
})

test_that("runSimulationBatch(saveSimulations) saves each simulation and does not overwrite (#206)", {
  dir <- file.path(tempfile(), "runs")
  on.exit(unlink(dirname(dir), recursive = TRUE), add = TRUE)
  pars <- lapply(1:2, function(s) createCompletePar(x = 10, y = 10, generations = 20, seed = s))
  out <- runSimulationBatch(pars, statistics = "richness", saveSimulations = dir, progress = FALSE)
  expect_equal(out$file, file.path(dir, c("sim_1.rds", "sim_2.rds")))
  expect_identical(readRDS(out$file[2])$Output, runSimulation(pars[[2]], progress = FALSE)$Output)
  local_mocked_bindings(.runBatch = function(...) stop("simulations ran"))
  expect_error(runSimulationBatch(pars, saveSimulations = dir), "overwrite")
})

test_that("runSimulationBatch() checks parameters and statistics before the simulations run (#203, #206)", {
  local_mocked_bindings(.runBatch = function(...) stop("simulations ran"))
  expect_error(runSimulationBatch(data.frame(x = 10), statistics = "legacy"), "subset")
  expect_error(runSimulationBatch(data.frame(specRate = c(1, -1)), statistics = "richness"), "Row 2 of pars.*specRate")
  pars <- list(createCompletePar(x = 10, y = 10), createCompletePar(x = 10, y = 10))
  pars[[2]]$specRate <- -1
  expect_error(runSimulationBatch(pars), "Element 2 of pars.*specRate")
  for (parallel in list("2", NA, NULL, -1, 1.5, 1:2))
    expect_error(runSimulationBatch(pars[1], parallel = parallel), "parallel must be")
})

test_that("runSimulationBatch() computes the statistics with R's random numbers set to the seed (#206)", {
  prior <- data.frame(specRate = 1, seed = 7L)
  fixed <- list(x = 10, y = 10, generations = 20)
  stat <- function(simu) c(u = runif(1))
  set.seed(5)
  a <- runSimulationBatch(prior, fixed, statistics = stat, progress = FALSE)
  set.seed(99)
  b <- runSimulationBatch(prior, fixed, statistics = stat, progress = FALSE)
  expect_identical(a$u, b$u)
  expect_equal(a$seed, 7L)
})

test_that("runSimulationBatch() keeps the rows, files and simulations of failed statistics with onError = \"NA\" (#206)", {
  dir <- file.path(tempfile(), "runs")
  on.exit(unlink(dirname(dir), recursive = TRUE), add = TRUE)
  prior <- data.frame(specRate = c(1, 2))
  stat <- function(simu) if (simu$Model$specRate == 2) stop("boom") else c(S = specRich(simu))
  expect_warning(out <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20), statistics = stat,
                                           keepSimulations = TRUE, saveSimulations = dir, onError = "NA",
                                           progress = FALSE), "1 of 2 simulations failed")
  expect_equal(is.na(out$table$S), c(FALSE, TRUE))
  expect_match(out$table$error[2], "boom")
  expect_true(all(file.exists(out$table$file))) # saved before the statistics failed
  expect_s3_class(out$simulations[[1]], "EcoPhyloSim")
  expect_true(is.na(out$simulations[[2]]))
  expect_match(attr(out$simulations[[2]], "error"), "boom")
  # a simulation that fails is not saved
  real <- runSimulation
  local_mocked_bindings(runSimulation = function(par, progress = TRUE) {
    if (par$specRate == 2) stop("simulation failed")
    real(par, progress)
  })
  expect_warning(failed <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20), statistics = "richness",
                                              saveSimulations = file.path(dirname(dir), "runs2"), onError = "NA",
                                              progress = FALSE), "simulation failed")
  expect_equal(is.na(failed$file), c(FALSE, TRUE))
  expect_true(file.exists(failed$file[1]))
  local_mocked_bindings(runSimulation = real)
  # all failed: the table has no statistics
  expect_warning(none <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20),
                                            statistics = function(simu) stop("boom"), onError = "NA",
                                            progress = FALSE), "2 of 2")
  expect_named(none, c("specRate", "seed", "error"))
  local_mocked_bindings(runSimulation = function(...) stop("simulation failed"))
  expect_warning(none <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20), statistics = "richness",
                                            onError = "NA", progress = FALSE), "2 of 2")
  expect_named(none, c("specRate", "seed", "error", "result", "generation", "richness"))
  local_mocked_bindings(runSimulation = real)
  # statistics that return no values fail with a clear message
  expect_error(runSimulationBatch(prior[1, , drop = FALSE], list(x = 10, y = 10, generations = 20),
                                  statistics = function(simu) NULL, progress = FALSE), "no values")
  expect_error(runSimulationBatch(prior[1, , drop = FALSE], list(x = 10, y = 10, generations = 20),
                                  statistics = function(simu) data.frame(a = numeric(0)), progress = FALSE),
               "no values")
  # as do unnamed values and names of other columns of the table
  expect_error(runSimulationBatch(prior[1, , drop = FALSE], list(x = 10, y = 10, generations = 20),
                                  statistics = specRich, progress = FALSE), "named")
  expect_error(runSimulationBatch(prior[1, , drop = FALSE], list(x = 10, y = 10, generations = 20),
                                  statistics = function(simu) c(seed = 1), progress = FALSE), "other columns.*seed")
})

test_that("runSimulationBatch() returns a list if the statistics cannot be combined (#206)", {
  prior <- data.frame(specRate = c(1, 2))
  stat <- function(simu) if (simu$Model$specRate == 1) c(a = 1) else c(a = 1, b = 2)
  expect_warning(out <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20), statistics = stat,
                                           progress = FALSE), "could not be combined")
  expect_false(is.data.frame(out))
  expect_length(out, 2)
})

test_that("runSimulationBatch() names simulations and tables after the scenarios (#206)", {
  # a data frame without statistics gives the simulations; its scenario column is not repeated
  prior <- data.frame(specRate = c(1, 2), scenario = c("a", "b"))
  simus <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20), progress = FALSE)
  expect_s3_class(simus, "EcoPhyloSimList")
  expect_named(simus, c("a", "b"))
  tab <- runSimulationBatch(prior, list(x = 10, y = 10, generations = 20), statistics = "richness",
                            progress = FALSE)
  expect_equal(tab$scenario, c("a", "b"))
  # only some parameter sets with a scenario
  pars <- lapply(1:2, function(s) createCompletePar(x = 10, y = 10, generations = 20, seed = s))
  pars[[1]]$scenario <- "A"
  expect_named(runSimulationBatch(pars, progress = FALSE), c("A", ""))
  expect_equal(runSimulationBatch(pars, statistics = "richness", progress = FALSE)$scenario, c("A", NA))
})

test_that("runSimulationBatch() checks which.result before the simulations run (#206)", {
  local_mocked_bindings(.runBatch = function(...) stop("simulations ran"))
  expect_error(runSimulationBatch(data.frame(specRate = 1), list(x = 10, y = 10, generations = 20),
                                  statistics = "richness", which.result = 3), "which.result")
})

test_that("runSimulationBatch(onError = \"NA\") keeps the other simulations if one fails (#158)", {
  p <- createCompletePar(x = 10, y = 10, generations = 10, seed = 1)
  bad <- p
  bad$x <- 0
  # invalid parameter sets stop the call before the first simulation, also with onError = "NA"
  expect_error(runSimulationBatch(list(p, bad, p), onError = "NA", progress = FALSE), "Must be >= 1")
  real <- runSimulation
  local_mocked_bindings(runSimulation = function(par, progress = TRUE) {
    if (par$seed == 2) stop("simulation failed")
    real(par, progress)
  })
  pars <- lapply(1:3, function(s) createCompletePar(x = 10, y = 10, generations = 10, seed = s))
  expect_error(runSimulationBatch(pars, progress = FALSE), "simulation failed")
  expect_warning(out <- runSimulationBatch(pars, onError = "NA", progress = FALSE), "1 of 3 simulations failed")
  expect_s3_class(out, "EcoPhyloSimList")
  expect_length(out, 3)
  expect_s3_class(out[[1]], "EcoPhyloSim")
  expect_true(is.na(out[[2]]))
  expect_match(attr(out[[2]], "error"), "simulation failed")
  skip_on_cran() # starts a cluster; the workers do not see the mock, so the statistics fail instead
  # the workers load the installed package, which is the one tested only in R CMD check (not with load_all)
  skip_if_not(file.exists(file.path(find.package("EcoPhyloSim"), "Meta", "package.rds")), "EcoPhyloSim is not installed")
  stat <- function(simu) if (simu$Model$seed == 2) stop("statistics failed") else c(S = 1)
  expect_warning(tab <- runSimulationBatch(pars, statistics = stat, parallel = 1, onError = "NA", progress = FALSE),
                 "1 of 3 simulations failed")
  expect_equal(tab$S, c(1, NA, 1))
  expect_match(tab$error[2], "statistics failed")
})

test_that("runSimulationBatch() gives the messages about each parameter set once (#206)", {
  fixed <- list(x = 10, y = 10, generations = 20, environment = 0.5, nicheWidth = 5)
  count <- function(pars, ...) length(testthat::capture_messages(runSimulationBatch(pars, ..., progress = FALSE)))
  expect_equal(count(data.frame(specRate = 1:2), fixed = fixed), 2)
  pars <- suppressMessages(lapply(1:2, function(s) do.call(createCompletePar, c(fixed, seed = s))))
  expect_equal(count(pars), 2)
})

test_that("runSimulationBatch() gives the same table and files in parallel, and stops the workers (#206)", {
  skip_on_cran() # starts a cluster
  skip_if_not(file.exists(file.path(find.package("EcoPhyloSim"), "Meta", "package.rds")), "EcoPhyloSim is not installed")
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  prior <- data.frame(specRate = 1:3)
  fixed <- list(x = 10, y = 10, generations = 20)
  run <- function(...) {
    set.seed(1)
    runSimulationBatch(prior, fixed, progress = FALSE, ...)
  }
  connections <- nrow(showConnections())
  tab <- run(statistics = "descriptive", parallel = 2, saveSimulations = dir)
  expect_identical(tab[names(tab) != "file"], run(statistics = "descriptive"))
  expect_equal(vapply(tab$file, function(f) specRich(readRDS(f)), 1, USE.NAMES = FALSE), tab$richness)
  expect_error(run(statistics = function(simu) stop("boom"), parallel = 2), "boom")
  expect_equal(nrow(showConnections()), connections)
  expect_equal(unlist(foreach::`%dopar%`(foreach::foreach(i = 1:2), i)), 1:2) # not the stopped cluster
})
