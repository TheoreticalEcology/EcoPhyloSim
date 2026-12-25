context("getMortalityData")

set.seed(1)
par <- createCompletePar(x = 20, y = 15, dispersal = 1, generations = c(10, 11, 13), # non-square grid
                         negativeDD = 1, negativeDDCut = 2, scenario = "test")
simu <- runSimulation(par)

# conspecific neighbors as in Landscape::localDissimilarity() (Grid.cpp), cell (x, y) = mat[y + 1, x + 1]
bruteCon <- function(sp, r) {
  X <- ncol(sp); Y <- nrow(sp); con <- matrix(0, Y, X)
  for (x in 0:(X - 1)) for (y in 0:(Y - 1)) for (dx in -r:r) {
    yl <- floor(sqrt(r^2 - dx^2))
    for (dy in -yl:yl) {
      nx <- (x + dx) %% X; ny <- (y + dy) %% Y
      if (!(nx == x && ny == y)) con[y + 1, x + 1] <- con[y + 1, x + 1] + (sp[y + 1, x + 1] == sp[ny + 1, nx + 1])
    }
  }
  c(con)
}

test_that("getCircularOffsets matches the C++ neighborhood", {
  expect_equal(nrow(EcoPhyloSim:::getCircularOffsets(1)), 4)
  expect_equal(nrow(EcoPhyloSim:::getCircularOffsets(3)), 28)
  expect_equal(nrow(EcoPhyloSim:::getCircularOffsets(0)), 0)
  expect_error(EcoPhyloSim:::getCircularOffsets(1.5))
})

test_that("getMortalityData counts conspecific neighbors on the torus", {
  dat <- getMortalityData(simu)
  expect_equal(nrow(dat), 2 * 20 * 15)
  expect_equal(unique(dat$census), c(10, 11))
  expect_equal(unique(dat$interval), c(1, 2))
  for (i in 1:2) {
    expect_equal(dat$con[dat$census == par$generations[i]], bruteCon(simu$Output[[i]]$specMat, 2))
  }
  expect_equal(getMortalityData(simu, radius = 1)$con[1:300], bruteCon(simu$Output[[1]]$specMat, 1))
  expect_true(all(getMortalityData(simu, radius = 0)$con == 0))
  # many species on a 7 x 4 grid; radius 4 wraps onto the focal cell, which is not counted, as in C++
  set.seed(2)
  mat <- function() matrix(sample(1:3, 28, replace = TRUE), nrow = 4, ncol = 7)
  fake <- structure(list(Model = list(generations = c(1, 2), negativeDDCut = 2),
                         Output = lapply(1:2, function(i) list(specMat = mat(), traitMat = mat(), compMat = mat(), envMat = mat()))),
                    class = "PhyloSim")
  for (r in 1:4) expect_equal(getMortalityData(fake, radius = r)$con, bruteCon(fake$Output[[1]]$specMat, r))
})

test_that("getMortalityData gives deaths and individual IDs", {
  dat <- getMortalityData(simu)
  d1 <- dat[dat$census == 10, ]; d2 <- dat[dat$census == 11, ]
  expect_equal(d1$died, c(simu$Output[[2]]$birthMat > 10))
  expect_equal(d1$envTrait, c(simu$Output[[1]]$traitMat))
  expect_equal(d1$species, c(simu$Output[[1]]$specMat))
  expect_true(any(d1$died) && any(!d1$died))
  expect_equal(d2$id[!d1$died], d1$id[!d1$died]) # survivors keep their ID
  expect_false(any(d2$id[d1$died] %in% d1$id)) # new individuals get new IDs
  expect_false(anyDuplicated(d2$id) > 0)
  # deaths come from birthMat alone, not from Model$generations (here no longer matching Output)
  expect_true(any(simu$Output[[3]]$birthMat == 11)) # survivors born after the stale census 10
  sub <- simu
  sub$Output <- simu$Output[2:3]
  expect_equal(getMortalityData(sub)$died, d2$died)
})

test_that("birthMat gives the generation of the birth of each individual (#237)", {
  for (i in 1:3) {
    b <- simu$Output[[i]]$birthMat
    expect_true(is.integer(b) && identical(dim(b), dim(simu$Output[[i]]$specMat)))
    expect_true(all(b >= 0 & b <= par$generations[i]))
    expect_true(any(b == par$generations[i])) # births in the last generation
  }
  # cells not replaced keep their birth generation
  kept <- simu$Output[[2]]$birthMat <= 10
  expect_equal(simu$Output[[2]]$birthMat[kept], simu$Output[[1]]$birthMat[kept])
  # global dispersal (simu has local dispersal)
  glo <- quietSimulation(x = 10, y = 10, dispersal = "global", generations = c(5, 6), seed = 1)
  expect_true(all(glo$Output[[2]]$birthMat >= 0 & glo$Output[[2]]$birthMat <= 6))
  expect_true(any(glo$Output[[2]]$birthMat == 6))
})

test_that("getMortalityData detects deaths without trait evolution (#237)", {
  # neutral and non-neutral, global and local dispersal; the trait method detected no death in these settings
  for (dispersal in list("global", 1)) for (negativeDD in c(0, 1)) {
    s <- quietSimulation(x = 30, y = 30, dispersal = dispersal, negativeDD = negativeDD, negativeDDKernel = "species",
                         generations = 100:102, seed = 1, traitEvolution = c(0, 0.01, 0.01))
    expect_silent(d <- getMortalityData(s))
    expect_gt(mean(d$died), 0.5) # about 1 - exp(-1) = 0.63 for random deaths, one death event per cell and generation
  }
})

test_that("getMortalityData does not count a trait jump at speciation as a death (#237)", {
  s <- quietSimulation(x = 30, y = 30, dispersal = "global", generations = 100:102, seed = 1, specRate = 20,
                       traitSpeciationJump = c(0.2, 0, 0))
  died <- getMortalityData(s)$died
  byTraits <- c(s$Output[[2]]$traitMat != s$Output[[1]]$traitMat, s$Output[[3]]$traitMat != s$Output[[2]]$traitMat)
  expect_false(any(died & !byTraits)) # every birth changes the trait (traitEvolution > 0)
  expect_true(any(byTraits & !died)) # survivors whose trait jumped at speciation
})

test_that("getMortalityData uses the traits for simulations without birthMat (#237)", {
  old <- simu
  for (i in 1:3) old$Output[[i]]$birthMat <- NULL
  expect_silent(dat <- getMortalityData(old))
  expect_equal(dat$died[dat$census == 10], c(simu$Output[[2]]$traitMat != simu$Output[[1]]$traitMat))
  old$Model$traitEvolution <- c(0, 0.01, 0.01)
  expect_warning(getMortalityData(old), "birth generations")
  # only the first result without birthMat: traits for the first interval, birthMat for the second
  mixed <- simu
  mixed$Output[[1]]$birthMat <- NULL
  dat <- getMortalityData(mixed)
  expect_equal(dat$died[dat$census == 10], c(simu$Output[[2]]$traitMat != simu$Output[[1]]$traitMat))
  expect_equal(dat$died[dat$census == 11], c(simu$Output[[3]]$birthMat != simu$Output[[2]]$birthMat))
  mixed$Model$traitEvolution <- c(0, 0.01, 0.01)
  expect_warning(getMortalityData(mixed), "birth generations")
})

test_that("getMortalityData works with lists and needs two recorded generations and traits", {
  lst <- getMortalityData(list(a = simu, b = simu))
  expect_equal(names(lst)[1], "run")
  expect_equal(lst$run, rep(c("a", "b"), each = 600))
  expect_equal(unique(getMortalityData(list(simu, simu))$run), 1:2)
  one <- runSimulation(createCompletePar(x = 10, y = 10, generations = 10))
  expect_error(getMortalityData(one), "two recorded generations")
  expect_error(getMortalityData(5), "PhyloSim object")
  expect_error(getMortalityData(list()), "PhyloSim object")
  neutral <- NeutralMod(x = 10, y = 10, generations = c(10, 11), seed = 1, progress = FALSE)
  expect_error(getMortalityData(neutral), "no birth generations and no traits")
  expect_error(getMortalityData(list(simu, neutral)), "no birth generations and no traits")
  expect_error(getAverageTraits(neutral, orderPhylo = FALSE), "no traits") # #212
})

test_that("getAverageTraits gives one row per species for both orderings (#200)", {
  s <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(100, 200), specRate = 2, seed = 1)
  species <- unique(as.vector(s$Output[[2]]$specMat))
  tr <- getAverageTraits(s, orderPhylo = FALSE)
  expect_equal(rownames(tr), as.character(species))
  expect_equal(unname(tr$envTrait), sapply(species, function(sp) mean(s$Output[[2]]$traitMat[s$Output[[2]]$specMat == sp])))
  expect_equal(sort(rownames(getAverageTraits(s))), sort(rownames(tr)))
  expect_named(tr, c("result", "generation", "species", "env", "envTrait", "compTrait", "neutralTrait")) # #212
  expect_equal(unique(tr[1:2]), data.frame(result = "gen200", generation = 200), ignore_attr = TRUE)
  one <- getAverageTraits(s$Output[[2]], orderPhylo = FALSE) # a single result has no name and generation
  expect_true(all(is.na(one[1:2])))
  expect_equal(one[-(1:2)], tr[-(1:2)])
})

test_that("getSpecies() and getSpeciesTraits() use the last result by default (#212)", {
  s <- quietSimulation(x = 20, y = 20, dispersal = 1, generations = c(100, 200), specRate = 2, seed = 1)
  expect_setequal(getSpecies(s), unique(as.vector(s$Output[[2]]$specMat)))
  all <- getSpecies(s, which.result = "all")
  expect_named(all, c("result", "generation", "species")) # #202
  expect_equal(unique(all$result), c("gen100", "gen200"))
  expect_equal(unique(all$generation), c(100, 200))
  expect_equal(all$species[all$generation == 200], getSpecies(s))
  sp <- getSpecies(s)[1]
  tr <- getSpeciesTraits(s, sp)
  expect_named(tr, c("result", "generation", "envTrait", "compTrait", "neutralTrait")) # #212
  expect_equal(unique(tr[1:2]), data.frame(result = "gen200", generation = 200))
  expect_equal(dim(getSpeciesTraits(s, max(s$Output[[2]]$specMat) + 1)), c(0, 5)) # species that does not occur
  expect_equal(tr$envTrait, s$Output[[2]]$traitMat[s$Output[[2]]$specMat == sp])
})

test_that("functions for one simulation stop with a clear error for other input (#212)", {
  simu <- fakeSimulation(matrix(1:4, 2))
  batch <- createEcoPhyloSimList(list(simu, simu))
  pdf(NULL)
  on.exit(dev.off())
  for (f in c("rac", "sac", "specRich", "getSpecies", "getSpeciesTraits", "getAverageTraits", "collessImbalance",
              "phyloReconstruct", "plotSpatialPhylo", "plotTraitDistribution", "calculateSummaryStatistics"))
    for (input in list(batch, 5, NULL)) expect_error(get(f)(input), "must be an EcoPhyloSim object", info = f)
  expect_equal(specRich(unclass(simu)), 4) # simulations made by hand may have no class
  expect_error(phyloReconstruct(simu), "neutral traits")
  for (input in list(simu, list(simu), list(1, 2), 5)) expect_error(createEcoPhyloSimList(input), "at least two simulations")
  failed <- structure(NA, error = "failed") # as returned by runSimulationBatch(onError = "NA")
  expect_length(createEcoPhyloSimList(list(unclass(simu), failed)), 2)
  expect_equal(suppressWarnings(getAverageTraits(unclass(simu), orderPhylo = FALSE))$envTrait, 1:4) # no neutral traits
  for (input in list(5, list(createCompletePar(), createCompletePar()),
                     list(a = createCompletePar(), b = createCompletePar()), data.frame(specRate = 1:2), simu))
    expect_error(runSimulation(input), "createCompletePar")
})
