# Regression test of the values returned by the analysis functions for one small simulation (#212).
# Only numbers are stored, without names or structure, so that interface changes (#199, #202)
# may adapt the calls and the extraction below (keeping the order of values), but not the snapshot.
# Exception: the entry summaryStatistics holds the descriptive set since the legacy set was removed (#203).

local_edition(3)

# all numbers of an output, in order, without names; factors by their labels
values <- function(x) {
  if (is.list(x)) return(unlist(lapply(x, values), use.names = FALSE))
  if (is.factor(x)) x <- as.character(x)
  as.numeric(x)
}

test_that("outputs of the analysis functions are numerically unchanged", {
  skip_on_cran()
  # two recorded generations, each selected explicitly; local dispersal, because PR #210 changes
  # results with global dispersal and the environment acting on recruitment
  simu <- quietSimulation(x = 30, y = 30, generations = c(100, 200), seed = 1, specRate = 2, dispersal = 1,
                          environment = 0.5, negativeDD = 0.5)
  traits <- getAverageTraits(simu, which.result = 2, orderPhylo = TRUE) # orderPhylo = FALSE changes with #200
  seeded <- function(expr) {set.seed(1); values(expr)}
  out <- list(
    rac = values(rac(simu, which.result = 2, plot = FALSE)[-(1:2)]), # without result and generation (#202)
    racFirst = values(rac(simu, which.result = 1, plot = FALSE)[-(1:2)]),
    summaryStatistics = values(calculateSummaryStatistics(simu, which.result = 2)[-(1:2)]), # descriptive set; the legacy set was removed (#203)
    colless = collessImbalance(simu, which.result = 2), # the other numbers of summary() are in summaryStatistics
    averageTraits = c(as.numeric(rownames(traits)), values(traits[c("env", "envTrait", "compTrait", "neutralTrait")])),
    speciesTraits = values(getSpeciesTraits(simu, speciesID = 360, which.result = 2)), # 13 individuals
    sac = seeded(sac(simu, which.result = 2, plotSize = c(2, 5, 10), nPlots = 10, plot = FALSE)[-(1:2)]),
    # since #204, nullModel() is phylogeneticDispersion()$p; its options abundance = TRUE and fun = "pd",
    # and the types "PhylPool" and "SamplePool" of calculatePhylogeneticDispersion(), were removed
    nullModel = seeded(suppressWarnings(nullModel(simu, which.result = 2, plotSize = 5, nPlots = 10,
                                                  nRep = 50))),
    es = expectedRichness(specRate = 2, dimensions = 30)
  )
  expect_snapshot_value(out, style = "deparse", tolerance = 1e-6)
})
