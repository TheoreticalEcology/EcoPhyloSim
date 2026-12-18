# Estimate of the coefficient of con, computed directly from getMortalityData()
directEstimate <- function(simu, results, radius = NULL) {
  sub <- simu
  sub$Output <- simu$Output[results]
  sub$Model$generations <- simu$Model$generations[results]
  d <- getMortalityData(sub, radius = radius)
  d <- d[d$interval == 1, ]
  fit <- glm(died ~ con + factor(species), family = binomial, data = d)
  c(estimate = unname(coef(fit)["con"]), se = unname(sqrt(diag(vcov(fit)))["con"]), n = nrow(d))
}

simu <- quietSimulation(x = 20, y = 20, dispersal = 1, negativeDD = 1, negativeDDCut = 2,
                        negativeDDKernel = "species", generations = c(50, 100:103), seed = 1)

test_that("conspecificDD() fits the GLM to the intervals of one generation (#205)", {
  out <- conspecificDD(simu)
  expect_named(out, c("estimate", "se", "n"))
  expect_equal(nrow(out), 1)
  expect_equal(unlist(out), directEstimate(simu, 1:5))
  expect_equal(out$n, 3 * 400) # the interval from 50 to 100 is not used
  expect_true(out$se > 0)
})

test_that("conspecificDD() uses the generations of the selected results (#205)", {
  out <- conspecificDD(simu, which.result = 3:5)
  expect_equal(unlist(out), directEstimate(simu, 3:5))
  expect_equal(out$n, 2 * 400)
  expect_equal(conspecificDD(simu, which.result = c(5, 3, 4)), out)
  # with the generations of the first results, the intervals would be wrong
  wrong <- simu
  wrong$Output <- simu$Output[3:5]
  wrong$Model$generations <- simu$Model$generations[1:3]
  expect_false(isTRUE(all.equal(conspecificDD(wrong), out)))
})

test_that("conspecificDD() passes radius to getMortalityData() (#205)", {
  expect_equal(unlist(conspecificDD(simu, radius = 1)), directEstimate(simu, 1:5, radius = 1))
  expect_equal(unlist(conspecificDD(simu)), directEstimate(simu, 1:5, radius = 2))
})

test_that("conspecificDD() is NA for one species (#205)", {
  fake <- fakeSimulation(list(matrix(1, 5, 5), matrix(1, 5, 5)))
  fake$Model$negativeDDCut <- 1
  fake$Output[[2]]$traitMat <- fake$Output[[1]]$traitMat + rep(0:1, length.out = 25) # some individuals died
  out <- conspecificDD(fake)
  expect_true(is.na(out$estimate) && is.na(out$se))
  expect_equal(out$n, 25)
})

test_that("conspecificDD() checks its arguments (#205)", {
  expect_error(conspecificDD(list(simu)), "EcoPhyloSim object")
  expect_error(conspecificDD(simu, which.result = 1:2), "consecutive")
  expect_error(conspecificDD(simu, which.result = 5), "consecutive")
  expect_error(conspecificDD(simu, which.result = 6), "which.result")
  expect_error(conspecificDD(simu, radius = 0))
  expect_error(conspecificDD(simu, radius = 1.5))
  expect_error(conspecificDD(NeutralMod(x = 10, y = 10, generations = c(10, 11), seed = 1, progress = FALSE)), "no traits")
})

test_that("conspecificDD() does not use intervals of more than one generation (#205)", {
  gaps <- quietSimulation(x = 20, y = 20, dispersal = 1, negativeDD = 1, negativeDDCut = 2,
                          negativeDDKernel = "species", generations = c(100, 101, 103), seed = 1)
  expect_equal(conspecificDD(gaps)$n, 400)
})

test_that("conspecificDD() is positive with conspecific negative density dependence (#205)", {
  neutral <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(50, 100:103), seed = 1)
  expect_gt(conspecificDD(simu)$estimate, 0.2)
  neutralFit <- conspecificDD(neutral)
  expect_lt(abs(neutralFit$estimate), 2 * neutralFit$se) # within two standard errors of 0
})

test_that("conspecificDD() is NA for degenerate fits, without warnings (#205)", {
  set.seed(1)
  species <- matrix(sample(1:3, 100, TRUE), 10, 10)
  withDeaths <- function(died) {
    fake <- fakeSimulation(list(species, species))
    fake$Model$negativeDDCut <- 1
    fake$Output[[1]]$traitMat <- matrix(runif(100), 10, 10)
    fake$Output[[2]]$traitMat <- fake$Output[[1]]$traitMat + died
    fake
  }
  na <- function(out) is.na(out$estimate) && is.na(out$se) && out$n == 100
  expect_true(na(conspecificDD(withDeaths(matrix(0, 10, 10))))) # nobody died
  expect_true(na(conspecificDD(withDeaths(matrix(1, 10, 10))))) # all died
  con <- getMortalityData(withDeaths(matrix(0, 10, 10)))$con
  expect_silent(out <- conspecificDD(withDeaths(matrix(con >= 2, 10, 10)))) # con separates the deaths
  expect_true(na(out))
  # a different species in each cell: con is always 0
  fake <- fakeSimulation(list(matrix(1:25, 5, 5), matrix(1:25, 5, 5)))
  fake$Model$negativeDDCut <- 1
  fake$Output[[2]]$traitMat <- fake$Output[[1]]$traitMat + rep(0:1, length.out = 25)
  out <- conspecificDD(fake)
  expect_true(is.na(out$estimate) && is.na(out$se))
  expect_equal(out$n, 25)
  # the fits that are not degenerate give estimates
  out <- conspecificDD(withDeaths(matrix(runif(100) < 0.5, 10, 10)))
  expect_true(is.finite(out$estimate) && is.finite(out$se))
})
