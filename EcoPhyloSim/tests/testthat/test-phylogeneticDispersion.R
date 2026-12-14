small <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(200, 400), specRate = 2, seed = 1)

test_that("phylogeneticDispersion returns one row per plot and result", {
  set.seed(1)
  d <- phylogeneticDispersion(small, plotSize = 5, nPlots = 4, nRep = 20)
  expect_s3_class(d, "data.frame")
  expect_named(d, c("result", "generation", "plotSize", "plot", "x", "y", "richness", "mpd", "nullMean", "nullSd",
                    "sesMetacommunity", "ses", "p"))
  expect_equal(nrow(d), 4)
  expect_equal(d$plotSize, rep(5, 4))
  expect_equal(unique(d$result), "gen400")
  expect_identical(attr(d, "null"), "metacommunity")
  expect_equal(d$ses, d$sesMetacommunity)
  all <- phylogeneticDispersion(small, which.result = "all", plotSize = 5, nPlots = 3, nRep = 20, null = "metacommunity")
  expect_equal(all$generation, rep(c(200, 400), each = 3))
  set.seed(1)
  expect_identical(phylogeneticDispersion(small, plotSize = 5, nPlots = 4, nRep = 20, null = "metacommunity"), d)
  expect_error(phylogeneticDispersion(small, plotSize = 21), "plotSize")
  expect_error(phylogeneticDispersion(list(small)), "EcoPhyloSim object")
  expect_error(phylogeneticDispersion(small, which.result = 3), "which.result")
})

test_that("step 1 of phylogeneticDispersion compares the MPD of the plots with null communities of the whole grid", {
  set.seed(2)
  d <- phylogeneticDispersion(small, plotSize = 5, nPlots = 5, nRep = 50, null = "metacommunity", abundanceWeighted = FALSE)
  # the plots are drawn first, as in localPlots()
  set.seed(2)
  com <- localPlots(small, plotSize = 5, nPlots = 5, community = TRUE)$communityTable
  dis <- stats::cophenetic(ape::drop.fossil(small$Output[[2]]$phylogeny))
  mpd <- picante::mpd(com, dis, abundance.weighted = FALSE)
  expect_equal(d$mpd, unname(ifelse(rowSums(com > 0) < 2, NA, mpd)))
  expect_equal(d$richness, unname(rowSums(com > 0)))
  expect_equal(d$sesMetacommunity, (d$mpd - d$nullMean) / d$nullSd)
  expect_true(all(d$p > 0 & d$p <= 1, na.rm = TRUE))
})

test_that("phylogeneticDispersion gives NA for plots with a single species", {
  set.seed(1)
  d <- phylogeneticDispersion(small, plotSize = 1, nPlots = 3, nRep = 10, null = "metacommunity")
  expect_true(all(d$richness == 1))
  expect_true(all(is.na(d$mpd) & is.na(d$ses) & is.na(d$p)))
})

test_that("a result with a single species gives NA rows and does not stop the other results", {
  single <- small
  single$Output[[1]]$specMat[] <- single$Output[[1]]$specMat[1]
  single$Output[[1]]$phylogeny <- 0 # as runSimulation() stores a result with a single species
  set.seed(1)
  d <- phylogeneticDispersion(single, which.result = "all", plotSize = 5, nPlots = 3, nRep = 20)
  first <- d[d$generation == 200, ]
  expect_equal(nrow(first), 3)
  expect_true(all(first$richness == 1))
  expect_true(all(is.na(first[, c("mpd", "nullMean", "nullSd", "sesMetacommunity", "ses", "p")])))
  expect_false(anyNA(d$p[d$generation == 400]))
  nullSimu <- lapply(1:2, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(200, 400),
                                                      specRate = 2, seed = 20 + s))
  n <- phylogeneticDispersion(single, which.result = "all", plotSize = 5, nPlots = 3, nRep = 20, null = "neutral",
                              nullSimu = nullSimu)
  expect_true(all(is.na(n$p[n$generation == 200])))
  expect_false(anyNA(n$p[n$generation == 400]))
  noPhylo <- small
  noPhylo$Output[[2]]$phylogeny <- NULL # as NeutralMod() results
  expect_error(phylogeneticDispersion(noPhylo, plotSize = 5, nPlots = 3, nRep = 20), "no phylogeny")
})

test_that("phylogeneticDispersion with null = 'neutral' uses the neutral simulations at the same generations", {
  nullSimu <- lapply(1:3, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(200, 400),
                                                      specRate = 2, seed = 10 + s))
  set.seed(1)
  d <- phylogeneticDispersion(small, which.result = "all", plotSize = 5, nPlots = 4, nRep = 20, null = "neutral",
                              nullSimu = nullSimu)
  expect_identical(attr(d, "null"), "neutral")
  expect_equal(nrow(d), 8)
  expect_false(isTRUE(all.equal(d$ses, d$sesMetacommunity)))
  expect_true(all(d$p > 0 & d$p <= 1, na.rm = TRUE))
  expect_error(phylogeneticDispersion(small, which.result = 1, null = "neutral", nullSimu = lapply(nullSimu, function(s) {
    s$Model$generations <- c(300, 400); s })), "no result at generation 200")
  other <- quietSimulation(x = 25, y = 20, dispersal = 1, generations = 400, specRate = 2, seed = 1)
  expect_error(phylogeneticDispersion(small, null = "neutral", nullSimu = list(other)), "same grid")
  expect_warning(phylogeneticDispersion(small, plotSize = 5, nPlots = 2, nRep = 5, nullSimu = nullSimu),
                 "only used with null = \"neutral\"")
  # neutral simulations run by the function, reproducibly
  set.seed(3)
  a <- phylogeneticDispersion(small, plotSize = 5, nPlots = 3, nRep = 20, null = "neutral", nSim = 2)
  set.seed(3)
  expect_identical(phylogeneticDispersion(small, plotSize = 5, nPlots = 3, nRep = 20, null = "neutral", nSim = 2), a)
})

test_that("phylogeneticDispersion accepts simulations saved before version 0.3.3", {
  old <- small
  class(old) <- "PhyloSim"
  names(old$Output) <- NULL
  old$Model$runs <- old$Model$generations
  old$Model$generations <- NULL
  set.seed(1)
  d <- phylogeneticDispersion(old, plotSize = 5, nPlots = 2, nRep = 10, null = "metacommunity")
  expect_equal(d$result, rep("gen400", 2))
})

test_that("the neutral reference has max(nPlots, 20) plots per simulation; nullSimu with other settings gives a warning", {
  nullSimu <- lapply(1:2, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = 400, specRate = 2, seed = 40 + s))
  set.seed(1)
  d <- phylogeneticDispersion(small, plotSize = 5, nPlots = 1, nRep = 20, null = "neutral", nullSimu = nullSimu)
  set.seed(1)
  s <- EcoPhyloSim:::.mpdSes(small$Output[[2]], 5, 1, 20, TRUE)$sesMetacommunity
  ref <- unlist(lapply(nullSimu, function(ns) EcoPhyloSim:::.mpdSes(ns$Output[[1]], 5, 20, 20, TRUE)$sesMetacommunity))
  ref <- ref[!is.na(ref)]
  expect_gt(length(ref), 30) # with nPlots plots per neutral simulation, at most 2 values, and p >= 1/3
  expect_equal(d$p, (1 + sum(ref <= s)) / (1 + length(ref)))
  other <- quietSimulation(x = 20, y = 20, dispersal = "global", generations = 400, specRate = 2, seed = 50)
  expect_warning(phylogeneticDispersion(small, plotSize = 5, nPlots = 2, nRep = 5, null = "neutral", nullSimu = list(other)),
                 "differ from simu in dispersal")
  other <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 400, specRate = 3, seed = 50)
  expect_warning(phylogeneticDispersion(small, plotSize = 5, nPlots = 2, nRep = 5, null = "neutral", nullSimu = list(other)),
                 "differ from simu in specRate")
  prot <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 400, specRate = 2, protracted = 2, seed = 51)
  expect_warning(phylogeneticDispersion(small, plotSize = 5, nPlots = 2, nRep = 5, null = "neutral", nullSimu = list(prot)),
                 "differ from simu in protracted")
  fis <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = 400, specRate = 2, fission = 1, seed = 52)
  expect_warning(phylogeneticDispersion(small, plotSize = 5, nPlots = 2, nRep = 5, null = "neutral", nullSimu = list(fis)),
                 "differ from simu in fission")
  # dispersal = 0 is global dispersal
  global <- quietSimulation(x = 20, y = 20, dispersal = "global", generations = 400, specRate = 2, seed = 53)
  zero <- quietSimulation(x = 20, y = 20, dispersal = 0, generations = 400, specRate = 2, seed = 54)
  expect_no_warning(phylogeneticDispersion(global, plotSize = 5, nPlots = 2, nRep = 5, null = "neutral",
                                           nullSimu = list(zero)))
})

test_that("with local dispersal, p-values of neutral simulations are about uniform only with the neutral null model (#204)", {
  skip_on_cran()
  simus <- lapply(1:12, function(s) quietSimulation(x = 30, y = 30, dispersal = 1, generations = 1000, seed = 100 + s))
  p <- function(null) {
    set.seed(1)
    unlist(lapply(seq_along(simus), function(i)
      phylogeneticDispersion(simus[[i]], null = null, nullSimu = if (null == "neutral") simus[-i], nPlots = 20)$p)) # leave one out
  }
  meta <- p("metacommunity")
  neutral <- p("neutral")
  # plots of one simulation share its phylogeny, so the p-values are not independent; hence wide bounds
  expect_gt(mean(meta < 0.05, na.rm = TRUE), 0.25) # metacommunity null: many plots look clustered
  expect_lt(mean(neutral < 0.05, na.rm = TRUE), 0.12)
  expect_gt(mean(neutral, na.rm = TRUE), 0.4)
  expect_lt(mean(neutral, na.rm = TRUE), 0.6)
})

test_that("step 2 of phylogeneticDispersion standardizes by the plots of the neutral simulations at the same generation", {
  nullSimu <- lapply(1:3, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(200, 400),
                                                      specRate = 2, seed = 20 + s))
  set.seed(1)
  d <- phylogeneticDispersion(small, which.result = "all", plotSize = 5, nPlots = 4, nRep = 20, null = "neutral",
                              nullSimu = nullSimu)
  # recompute: step 1 of small, then step 1 of 20 plots (max(nPlots, 20)) of each neutral simulation per generation
  set.seed(1)
  own <- lapply(1:2, function(r) EcoPhyloSim:::.mpdSes(small$Output[[r]], 5, 4, 20, TRUE))
  ref <- lapply(nullSimu, function(ns) lapply(1:2, function(r) EcoPhyloSim:::.mpdSes(ns$Output[[r]], 5, 20, 20, TRUE)$sesMetacommunity))
  for (r in 1:2) {
    pooled <- unlist(lapply(ref, `[[`, r))
    pooled <- pooled[!is.na(pooled)]
    s <- own[[r]]$sesMetacommunity
    rows <- d$generation == c(200, 400)[r]
    expect_equal(d$sesMetacommunity[rows], s)
    expect_equal(d$ses[rows], (s - mean(pooled)) / sd(pooled))
    expect_equal(d$p[rows], vapply(s, function(v) if (is.na(v)) NA_real_ else (1 + sum(pooled <= v)) / (1 + length(pooled)), 1))
  }
  # small sesMetacommunity, i.e. clustering, gives small p (within a generation, which has one reference)
  for (g in c(200, 400)) {
    ok <- !is.na(d$ses) & d$generation == g
    expect_false(is.unsorted(d$p[ok][order(d$ses[ok])])) # p increases with ses (ties possible)
  }
})

test_that("phylogeneticDispersion warns if the neutral simulations give no reference values", {
  nullSimu <- lapply(1:2, function(s) quietSimulation(x = 20, y = 20, dispersal = 1, generations = 400, specRate = 2, seed = 30 + s))
  set.seed(1)
  expect_warning(d <- phylogeneticDispersion(small, plotSize = 1, nPlots = 3, nRep = 10, null = "neutral", nullSimu = nullSimu),
                 "Fewer than two plots")
  expect_true(all(is.na(d$ses) & is.na(d$p)))
  expect_error(phylogeneticDispersion(small, null = "neutral", nullSimu = list(1)), "list of EcoPhyloSim objects")
  expect_error(phylogeneticDispersion(small, null = "metacommunity", nRep = 1), "nRep")
  # unsorted results
  set.seed(1)
  expect_equal(phylogeneticDispersion(small, which.result = c(2, 1), plotSize = 5, nPlots = 2, nRep = 10, null = "neutral",
                                      nSim = 2)$generation,
               rep(c(400, 200), each = 2))
})

test_that("with global dispersal, p-values of neutral simulations are about uniform also with the metacommunity null model (#186)", {
  skip_on_cran()
  simus <- lapply(1:6, function(s) quietSimulation(x = 30, y = 30, dispersal = "global", generations = 1000, specRate = 5, seed = 200 + s))
  set.seed(1)
  p <- unlist(lapply(simus, function(s) phylogeneticDispersion(s, null = "metacommunity", plotSize = 5, nPlots = 50)$p))
  expect_gt(mean(p, na.rm = TRUE), 0.4)
  expect_lt(mean(p, na.rm = TRUE), 0.6)
  expect_lt(mean(p < 0.05, na.rm = TRUE), 0.12) # plots overlap and share one null distribution, so no strict test
})

test_that("errors in neutral simulations are passed on; a single species gives NA", {
  big <- function(result) stop(errorCondition("tree too large", class = "largeTree"))
  expect_error(EcoPhyloSim:::.sesAt(400, big)(small), class = "largeTree")
  expect_error(EcoPhyloSim:::.sesAt(400, function(result) stop("some bug"))(small), "some bug")
  single <- small
  single$Output[[2]]$phylogeny <- 0 # as runSimulation() stores a result with a single species
  expect_equal(EcoPhyloSim:::.sesAt(400, function(result) stop("not called"))(single), list(NA_real_))
})

test_that(".seeded() draws the plots of a neutral simulation from its own seed", {
  f <- EcoPhyloSim:::.seeded(function(ns) runif(3))
  set.seed(1); a <- f(small)
  set.seed(2); b <- f(small)
  expect_equal(a, b)
})

test_that("the neutral simulations have the grid, dispersal and speciation of simu", {
  s <- quietSimulation(x = 20, y = 25, dispersal = 2, generations = 50, specRate = 3, protracted = 2,
                       fission = 1, prunePhylogeny = FALSE, convertToBinaryTree = FALSE, seed = 1)
  p <- EcoPhyloSim:::.neutralPars(s, c(50, 20, 50), nSim = 2)
  expect_length(p, 2)
  for (q in p) {
    copied <- c("x", "y", "dispersal", "specRate", "protracted", "fission", "prunePhylogeny", "convertToBinaryTree")
    expect_equal(q[copied], s$Model[copied])
    expect_equal(modelGenerations(q), c(20, 50))
    expect_equal(c(q$environment, q$negativeDD), c(0, 0))
  }
  expect_false(identical(p[[1]]$seed, p[[2]]$seed))
})
