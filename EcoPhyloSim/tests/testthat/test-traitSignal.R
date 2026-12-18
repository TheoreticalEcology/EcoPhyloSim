# Result with 5 species on a 5 x 5 grid, a tree and given traits per species
fakeTraitResult <- function(envTrait = c(1, 2, 3, 4, 5), compTrait = c(5, 3, 1, 2, 4), neutralTrait = rep(1, 5)) {
  specMat <- matrix(rep(1:5, 5), 5, 5)
  list(specMat = specMat, envMat = matrix(c(3, 5, 1, 4, 2)[specMat], 5), traitMat = matrix(envTrait[specMat], 5),
       compMat = matrix(compTrait[specMat], 5), neutMat = matrix(neutralTrait[specMat], 5),
       phylogeny = ape::read.tree(text = "((s1:1,s2:1):2,((s3:1,s4:1):1,s5:2):1);"))
}
fakeTraitSimulation <- function(results) {
  structure(list(Model = list(x = 5, y = 5, generations = seq_along(results) * 10), Output = results),
            class = c("EcoPhyloSim", "PhyloSim"))
}

test_that("traitSignal() returns K and p of picante::phylosignal()", {
  simu <- fakeTraitSimulation(list(fakeTraitResult()))
  set.seed(1)
  out <- traitSignal(simu, nRep = 99)
  expect_named(out, c("result", "generation", "trait", "K", "p"))
  expect_equal(out$trait, c("envTrait", "compTrait", "neutralTrait"))
  phy <- simu$Output[[1]]$phylogeny
  set.seed(1)
  env <- picante::phylosignal(setNames(1:5, paste0("s", 1:5))[phy$tip.label], phy, reps = 99)
  comp <- picante::phylosignal(setNames(c(5, 3, 1, 2, 4), paste0("s", 1:5))[phy$tip.label], phy, reps = 99)
  expect_equal(out$K[1:2], c(env$K, comp$K))
  expect_equal(out$p[1:2], c(env$PIC.variance.P, comp$PIC.variance.P))
  # the constant neutral trait
  expect_true(is.na(out$K[3]) && is.na(out$p[3]))
  # the same with the same seed
  set.seed(1)
  expect_equal(traitSignal(simu, nRep = 99), out)
})

test_that("traitSignal() uses only the extant species and their mean traits", {
  result <- fakeTraitResult()
  result$phylogeny <- ape::read.tree(text = "(((s1:1,s2:1):2,((s3:1,s4:1):1,s5:2):1):1,s9:1);")
  # individuals with different traits: species 1 has the mean 1 as in fakeTraitResult()
  result$traitMat[1, ] <- c(0, 0, 0, 2, 3) # mean 1, median 0
  set.seed(2)
  out <- traitSignal(fakeTraitSimulation(list(result)), nRep = 19)
  set.seed(2)
  expect_equal(out, traitSignal(fakeTraitSimulation(list(fakeTraitResult())), nRep = 19))
})

test_that("traitSignal() is NA without phylogeny, traits or enough species", {
  na <- function(out) all(is.na(out$K)) && all(is.na(out$p)) && nrow(out) == 3
  # two species
  result <- fakeTraitResult()
  result$specMat[] <- rep(1:2, length.out = 25)
  expect_true(na(traitSignal(fakeTraitSimulation(list(result)))))
  # one species: no phylogeny
  result <- fakeTraitResult()
  result$specMat[] <- 1
  result$phylogeny <- 0
  expect_true(na(traitSignal(fakeTraitSimulation(list(result)))))
  # NeutralMod(): no traits and no phylogeny
  expect_true(na(traitSignal(NeutralMod(x = 10, y = 10, generations = 50, seed = 1))))
})

test_that("traitSignal() works with several results", {
  simu <- fakeTraitSimulation(list(fakeTraitResult(), fakeTraitResult(envTrait = c(5, 1, 4, 2, 3))))
  set.seed(3)
  out <- traitSignal(simu, which.result = "all", nRep = 19)
  expect_named(out, c("result", "generation", "trait", "K", "p"))
  expect_equal(out$generation, rep(c(10, 20), each = 3))
  set.seed(5); first <- traitSignal(simu, which.result = 1, nRep = 19); last <- traitSignal(simu, nRep = 19)
  set.seed(5); all <- traitSignal(simu, which.result = "all", nRep = 19)
  expect_equal(unlist(all[, c("K", "p")]), unlist(rbind(first, last)[, c("K", "p")]))
  expect_equal(out$K[1], traitSignal(simu, which.result = 1, nRep = 19)$K[1])
})

test_that("traitSignal() works with a simulation", {
  simu <- quietSimulation(x = 20, y = 20, dispersal = 1, environment = 1, generations = 500, seed = 1)
  set.seed(1)
  out <- traitSignal(simu, nRep = 19)
  expect_equal(nrow(out), 3)
  expect_true(all(is.finite(out$K)))
  expect_true(all(out$p > 0 & out$p <= 1))
})

test_that("traitSignal() checks its arguments", {
  simu <- fakeTraitSimulation(list(fakeTraitResult()))
  expect_error(traitSignal(list(simu)), "EcoPhyloSim object")
  expect_error(traitSignal(simu, nRep = 0))
  expect_error(traitSignal(simu, nRep = 1.5))
  expect_error(traitSignal(simu, which.result = 2))
})

test_that("traitSignal() works for the neutral trait and at 3 species", {
  simu <- fakeTraitSimulation(list(fakeTraitResult(neutralTrait = c(2, 1, 5, 3, 4))))
  phy <- simu$Output[[1]]$phylogeny
  set.seed(4)
  out <- traitSignal(simu, nRep = 19)
  set.seed(4)
  invisible(picante::phylosignal(setNames(1:5, paste0("s", 1:5))[phy$tip.label], phy, reps = 19))
  invisible(picante::phylosignal(setNames(c(5, 3, 1, 2, 4), paste0("s", 1:5))[phy$tip.label], phy, reps = 19))
  neutral <- picante::phylosignal(setNames(c(2, 1, 5, 3, 4), paste0("s", 1:5))[phy$tip.label], phy, reps = 19)
  expect_equal(unlist(out[3, c("K", "p")]), c(K = neutral$K, p = neutral$PIC.variance.P))
  # three species: K and p are computed
  result <- fakeTraitResult()
  result$specMat[] <- rep(1:3, length.out = 25)
  out <- traitSignal(fakeTraitSimulation(list(result)), nRep = 19)
  expect_true(all(is.finite(out$K[1:2])))
  expect_true(all(out$p[1:2] > 0 & out$p[1:2] <= 1))
})

test_that("traitSignal() is NA if phylosignal() fails", {
  result <- fakeTraitResult()
  result$phylogeny <- ape::read.tree(text = "((s1:1,s2:1):2,((s3:0,s4:0):2,s5:2):1);")
  expect_error(picante::phylosignal(setNames(1:5, paste0("s", 1:5))[result$phylogeny$tip.label],
                                    result$phylogeny, reps = 9))
  out <- traitSignal(fakeTraitSimulation(list(result)), nRep = 9)
  expect_true(is.na(out$K[1]) && is.na(out$p[1]))
})

test_that("traitSignal() resolves polytomies and drops extinct species", {
  result <- fakeTraitResult()
  # polytomy of s3, s4 and s5, and the extinct species s9
  result$phylogeny <- ape::read.tree(text = "(((s1:1,s2:1):2,(s3:2,s4:2,s5:2):1):1,s9:2);")
  # phylosignal() prints a message about the dropped tip before it fails
  capture.output(expect_error(picante::phylosignal(setNames(1:5, paste0("s", 1:5)), result$phylogeny, reps = 9)))
  set.seed(6)
  out <- traitSignal(fakeTraitSimulation(list(result)), nRep = 19)
  phy <- ape::multi2di(ape::keep.tip(result$phylogeny, paste0("s", 1:5)), random = FALSE)
  set.seed(6)
  env <- picante::phylosignal(setNames(1:5, paste0("s", 1:5))[phy$tip.label], phy, reps = 19)
  expect_equal(unlist(out[1, c("K", "p")]), c(K = env$K, p = env$PIC.variance.P))
})

test_that("traitSignal() and which.result with indices", {
  simu <- fakeTraitSimulation(list(fakeTraitResult(), fakeTraitResult(envTrait = c(5, 1, 4, 2, 3))))
  expect_equal(traitSignal(simu, which.result = c(2, 1), nRep = 9)$generation, rep(c(20, 10), each = 3))
})

test_that("traitSignal() is NA with a phylogeny but without traits", {
  result <- fakeTraitResult()
  result$traitMat <- result$compMat <- result$neutMat <- NULL
  out <- traitSignal(fakeTraitSimulation(list(result)), nRep = 9)
  expect_true(all(is.na(out$K)) && all(is.na(out$p)))
})

test_that("traitSignal() pairs species and traits when they appear in another order (#205)", {
  result <- fakeTraitResult()
  result$specMat <- matrix(rep(c(3, 1, 5, 2, 4), 5), 5, 5)
  result$traitMat <- matrix(c(1, 2, 3, 4, 5)[result$specMat], 5)
  result$compMat <- matrix(c(5, 3, 1, 2, 4)[result$specMat], 5)
  set.seed(3)
  out <- traitSignal(fakeTraitSimulation(list(result)), nRep = 19)
  phy <- result$phylogeny
  set.seed(3)
  env <- picante::phylosignal(setNames(1:5, paste0("s", 1:5))[phy$tip.label], phy, reps = 19)
  comp <- picante::phylosignal(setNames(c(5, 3, 1, 2, 4), paste0("s", 1:5))[phy$tip.label], phy, reps = 19)
  expect_equal(out$K[1:2], c(env$K, comp$K))
})
