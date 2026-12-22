test_that("simulateReferenceTable() returns parameters, seeds and statistics (#212)", {
  prior <- data.frame(specRate = c(1, 2, 3))
  fixed <- list(x = 10, y = 10, generations = 20)
  set.seed(1)
  ref <- simulateReferenceTable(prior, fixed, progress = FALSE)
  expect_equal(nrow(ref), 3)
  expect_type(ref$seed, "integer")
  expect_equal(ref$specRate, prior$specRate)
  expect_true(all(is.na(ref$error)))
  # reproducible with set.seed(), and each row can be rerun with its seed
  set.seed(1)
  expect_identical(simulateReferenceTable(prior, fixed, progress = FALSE), ref)
  simu <- runSimulation(createCompletePar(x = 10, y = 10, generations = 20, specRate = 2, seed = ref$seed[2]),
                        progress = FALSE)
  expect_equal(ref$richness[2], specRich(simu))
  # own statistics; a failed simulation gives NA and its error message
  expect_warning(own <- simulateReferenceTable(prior, fixed, progress = FALSE, statistics = function(simu) {
    if (simu$Model$specRate == 2) stop("failed")
    c(S = specRich(simu))
  }), "1 of 3 simulations failed")
  expect_equal(is.na(own$S), c(FALSE, TRUE, FALSE))
  expect_match(own$error[2], "failed")
  expect_error(simulateReferenceTable(prior, list(specRate = 1)), "both")
})

test_that("runSimulationBatch(strip = \"summaries\") returns a data frame (#212)", {
  pars <- lapply(1:2, function(s) createCompletePar(x = 10, y = 10, generations = 20, seed = s, calculateSummaries = TRUE))
  out <- runSimulationBatch(pars, strip = "summaries", progress = FALSE)
  expect_s3_class(out, "data.frame")
  expect_equal(out$simulation, 1:2)
  pars <- lapply(1:2, function(s) createCompletePar(x = 10, y = 10, generations = 20, seed = s))
  expect_warning(runSimulationBatch(pars, strip = "summaries", progress = FALSE), "calculateSummaries")
})

test_that("simulateReferenceTable() checks the names of statistics before the simulations run (#203)", {
  local_mocked_bindings(runSimulationBatch = function(...) stop("simulations ran"))
  expect_error(simulateReferenceTable(data.frame(x = 10), statistics = "legacy"), "statistics")
})
