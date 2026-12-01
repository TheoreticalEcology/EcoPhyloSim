# Pilot for the burn-in of #133 (createCompletePar(burnIn = ...)), run with a prototype that could also switch specRate:
# does a run with a short burn-in (faster trait evolution, a trait jump at speciation and/or a higher speciation
# rate during the first 1000 generations, then the default values) reach the same state as a long run with the
# default values throughout?
#
# Scenario "dd" (setting of #133): 50 x 50 cells, dispersal = 1, negativeDD = 1, negativeDDCut = 2, absolute
# kernel, specRate = 1, other arguments at their defaults. Scenario "env": 50 x 50, dispersal = 1, environment = 1,
# specRate = 2, no density dependence (the setting in which phylogenetic statistics had not settled after 50,000
# generations, see the comments on #133). Burn-in variants (generations 1-1000, then the target values):
#   none       no burn-in (reference)
#   evol       traitEvolution 0.05 for the trait under selection (competition in "dd", environment in "env")
#   jump       traitSpeciationJump 0.3 for that trait
#   spec       specRate 5 (dd) or 10 (env)
#   spec_evol  spec and evol together
# 20 seeds per variant; 6 consecutive censuses (g + 0:5) at g = 1000, 2000, 3000, 5000, 10000, 20000, 50000, 100000.
# Per census block: logit slope of mortality per conspecific neighbor (radius 2, getMortalityData(), "dd" only),
# sd of the competition and environmental trait, richness, gamma statistic and root time of the extant tree
# (generation of the root node; > 1000 means no extant lineage split during the burn-in).
# Run with R 4.6.2, Windows 11, 6 parallel workers, about 15-30 minutes, from this folder:  Rscript burnInPhase.R
# The variants none, evol and jump run with the current package; without spec and spec_evol, the summary
# goes to summary-noSpec.csv, so that the committed summary.csv is kept. The variants spec and spec_evol need the
# prototype that could also switch specRate (prototype-specRate.patch applied to commit 1c778ea, 0.3.2.9000,
# installed in the library given by R_LIBS); summary.csv was computed with it for all variants.
# Raw per-run tables go to results/ (not committed); summary.csv is committed.
library(parallel)

gens <- c(1000, 2000, 3000, 5000, 10000, 20000, 50000, 100000)
seeds <- 1:20
burnInGen <- 1000
variants <- c("none", "evol", "jump") # add "spec", "spec_evol" with the prototype (see header)
jobs <- expand.grid(variant = variants, scenario = c("dd", "env"), seed = seeds, stringsAsFactors = FALSE)

makePar <- function(scenario, variant, seed) {
  t <- if (scenario == "dd") 2 else 1 # index of the trait under selection
  boost <- function(value) { v <- c(0.01, 0.01, 0.01); v[t] <- value; v }
  b <- switch(variant, none = NULL,
              evol = list(traitEvolution = boost(0.05)),
              jump = list(traitSpeciationJump = { v <- c(0, 0, 0); v[t] <- 0.3; v }),
              spec = list(specRate = if (scenario == "dd") 5 else 10),
              spec_evol = list(specRate = if (scenario == "dd") 5 else 10, traitEvolution = boost(0.05)))
  if (!is.null(b)) b <- c(setNames(list(burnInGen), if (any(grepl("spec", variants))) "generations" else "runs"), b) # prototype: generations
  runs <- c(outer(0:5, gens, "+"))
  if (scenario == "dd") {
    EcoPhyloSim::createCompletePar(x = 50, y = 50, dispersal = 1, negativeDD = 1, negativeDDCut = 2,
                                   runs = runs, seed = seed, burnIn = b)
  } else {
    EcoPhyloSim::createCompletePar(x = 50, y = 50, dispersal = 1, environment = 1, specRate = 2,
                                   runs = runs, seed = seed, burnIn = b)
  }
}

runOne <- function(i) {
  j <- jobs[i, ]
  file <- file.path("results", sprintf("%s_%s_seed%02d.rds", j$scenario, j$variant, j$seed))
  if (file.exists(file)) return(readRDS(file))
  par <- makePar(j$scenario, j$variant, j$seed)
  simu <- suppressWarnings(EcoPhyloSim::runSimulation(par, progress = FALSE))
  out <- do.call(rbind, lapply(gens, function(g) {
    idx <- which(par$runs %in% (g + 0:5))
    o <- simu$Output[[idx[1]]]
    slope <- NA
    if (j$scenario == "dd") {
      sub <- simu
      sub$Output <- simu$Output[idx]; sub$Model$runs <- par$runs[idx]
      d <- EcoPhyloSim::getMortalityData(sub)
      slope <- unname(coef(glm(died ~ con, family = binomial, data = d))[2])
    }
    tree <- o$phylogeny
    nTips <- if (inherits(tree, "phylo")) ape::Ntip(tree) else 1
    gamma <- if (nTips >= 3) ape::gammaStat(tree) else NA
    # tips of extant species end at census + 0.5 (see runSimulation())
    rootTime <- if (nTips >= 2) g + 0.5 - max(ape::node.depth.edgelength(tree)) else NA
    data.frame(scenario = j$scenario, variant = j$variant, seed = j$seed, generation = g, slope = slope,
               sdComp = sd(c(o$compMat)), sdEnv = sd(c(o$traitMat)), richness = length(unique(c(o$specMat))),
               gamma = gamma, rootTime = rootTime, rootAfterBurnIn = rootTime > burnInGen)
  }))
  saveRDS(out, file)
  out
}

dir.create("results", showWarnings = FALSE)
cl <- makeCluster(6)
clusterExport(cl, c("jobs", "gens", "burnInGen", "makePar"))
res <- do.call(rbind, parLapply(cl, seq_len(nrow(jobs)), runOne))
stopCluster(cl)

# mean and standard error over seeds; P100k: p-value of a Welch t-test against the reference (no burn-in) at
# generation 100000, the state closest to equilibrium in this study
vars <- c("slope", "sdComp", "sdEnv", "richness", "gamma", "rootAfterBurnIn")
agg <- do.call(rbind, lapply(split(res, list(res$scenario, res$variant, res$generation), drop = TRUE), function(d) {
  ref <- res[res$scenario == d$scenario[1] & res$variant == "none", ]
  row <- data.frame(scenario = d$scenario[1], variant = d$variant[1], generation = d$generation[1])
  for (v in vars) {
    x <- as.numeric(d[[v]])
    row[[v]] <- mean(x, na.rm = TRUE)
    row[[paste0(v, "Se")]] <- sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
    if (v != "rootAfterBurnIn") {
      pTest <- function(y) tryCatch(t.test(x, as.numeric(y))$p.value, error = function(e) NA)
      row[[paste0(v, "P100k")]] <- pTest(ref[[v]][ref$generation == max(gens)])
    }
  }
  row
}))
agg <- agg[order(agg$scenario, match(agg$variant, variants), agg$generation), ]
num <- sapply(agg, is.numeric) & names(agg) != "generation"
agg[num] <- signif(agg[num], 3)
write.csv(agg, if (all(c("spec", "spec_evol") %in% variants)) "summary.csv" else "summary-noSpec.csv", row.names = FALSE)
print(agg[, c("scenario", "variant", "generation", vars)], row.names = FALSE)
