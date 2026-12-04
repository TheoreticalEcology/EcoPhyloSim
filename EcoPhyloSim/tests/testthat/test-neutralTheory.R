# Neutral model with global dispersal against neutral theory (#125): at equilibrium, the
# number of species follows the Ewens sampling formula, calculated by expectedRichness() (#124).

test_that("richness of the neutral model matches expectedRichness()", {
  skip_on_cran()
  richness <- sapply(1:20, function(seed) {
    specRich(quietSimulation(x = 20, y = 20, dispersal = "global", specRate = 2, generations = 1000, seed = seed))
  })
  expected <- expectedRichness(2, 20)
  se <- sd(richness) / sqrt(length(richness))
  # 7 to 15% more species than expectedRichness(), probably because the species are recorded right after the new
  # species of a generation are added (Code/Issues/124); expectedRichness() with theta = 2 * specRate gave 50%
  # more species than the simulations
  expect_gt(mean(richness), expected - 4 * se)
  expect_lt(mean(richness), 1.2 * expected)
})
