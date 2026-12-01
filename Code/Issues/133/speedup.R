# #133: how much sooner the burn-in phase reaches the equilibrium, from the per-run results of burnIn.R
# (measurement, results/) and burnInPhase.R (pilot, results/ of that run; "dd" and "env" scenarios).
# - Equilibrium of a run without burn-in: per-seed mean over generations 20,000, 50,000 and 100,000 (pilot, none).
# - T50 / T90: generation at which the mean CNDD slope reaches 50 % / 90 % of that equilibrium (linear
#   interpolation on log(generation) between censuses); 95 % intervals from 2,000 bootstrap samples of seeds
#   (seeds 1-10 of the measurement are the same runs as seeds 1-10 of the pilot and are resampled jointly).
#   Up to the end of the burn-in (generation 1,000), a run with burn-in is the same model as a run with the
#   burn-in values throughout, so the censuses at 100, 300 and 1,000 of the measurement with traitEvolution 0.05
#   give the burn-in curve before the switch. The pilot census at 1,000 (generations 1,000-1,005) lies after the
#   switch; a share not reached before the switch is counted as reached at the switch (generation 1,000).
# - Distance to equilibrium per variant and census: mean difference to the equilibrium of runs without burn-in,
#   with a 95 % Welch interval (seeds differ between variants; censuses of one variant share seeds).
# Reads only the saved results (no simulations; bootstrap seed 1); run with R 4.6.2 after burnIn.R and
# burnInPhase.R, from this folder:  Rscript speedup.R   (optional argument: folder of the pilot results)
args <- commandArgs(trailingOnly = TRUE)
pilotDir <- if (length(args)) args[1] else "results"
set.seed(1)
readDir <- function(d, pattern) do.call(rbind, lapply(list.files(d, pattern, full.names = TRUE), readRDS))
pilot <- readDir(pilotDir, "^(dd|env)_(none|evol|jump)_seed")
meas <- readDir("results", "^abs_w0(_evol0.05)?_seed")

eq <- function(d, v) tapply(d[[v]][d$generation >= 20000], d$seed[d$generation >= 20000], mean)
tReach <- function(curve, gens, target) { # first crossing, interpolated on log(generation)
  i <- which(curve >= target)[1]
  if (is.na(i)) return(NA)
  if (i == 1) return(gens[1])
  exp(approx(curve[(i - 1):i], log(gens[(i - 1):i]), target)$y)
}
meanCurve <- function(d, v, seeds) sapply(split(d, d$generation), function(x) mean(x[[v]][match(seeds, x$seed)]))

dd <- pilot[pilot$scenario == "dd", ]
none <- dd[dd$variant == "none", ]; seeds <- sort(unique(none$seed)); gens <- sort(unique(none$generation))
evolM <- meas[meas$setting == "abs_w0_evol0.05", ]; seedsM <- sort(unique(evolM$seed))
gensM <- sort(unique(evolM$generation))
evolP <- dd[dd$variant == "evol", ]
est <- function(s) {
  sM <- s[s %in% seedsM]; sP <- s[s %in% seedsE]
  S <- mean(eq(none, "slope")[as.character(s)])
  cN <- meanCurve(none, "slope", s)
  cB <- meanCurve(evolM, "slope", sM)[gensM <= 1000] # before the switch
  after <- meanCurve(evolP, "slope", sP)[1] / S # pilot census at 1,000, after the switch
  tB <- function(p) { t <- tReach(cB, gensM[gensM <= 1000], p * S); if (is.na(t) && after >= p) 1000 else t }
  c(S = S, T50none = tReach(cN, gens, 0.5 * S), T90none = tReach(cN, gens, 0.9 * S),
    T50burnIn = tB(0.5), T90burnIn = tB(0.9), fracBefore = cB[length(cB)] / S, fracAfter = after)
}
seedsE <- sort(unique(evolP$seed))
point <- est(seeds)
boot <- t(replicate(2000, { s <- sample(seeds, replace = TRUE)
  while (!any(s %in% seedsM)) s <- sample(seeds, replace = TRUE)
  est(s) }))
boot <- cbind(boot, speedup90 = boot[, "T90none"] / boot[, "T90burnIn"],
              speedup50 = boot[, "T50none"] / boot[, "T50burnIn"])
point <- c(point, speedup90 = point[["T90none"]] / point[["T90burnIn"]],
           speedup50 = point[["T50none"]] / point[["T50burnIn"]])
cat("CNDD slope, scenario dd (estimate and 95 % bootstrap interval):\n")
print(round(cbind(estimate = point, t(apply(boot, 2, quantile, c(0.025, 0.975), na.rm = TRUE))), 3))

cat("\nDifference to the equilibrium without burn-in (mean, 95 % interval):\n")
for (sc in c("dd", "env")) {
  d <- pilot[pilot$scenario == sc, ]
  vars <- if (sc == "dd") c("slope", "sdComp", "richness", "gamma") else c("sdEnv", "richness", "gamma")
  ref <- d[d$variant == "none", ]
  out <- do.call(rbind, lapply(split(d, list(d$variant, d$generation), drop = TRUE), function(x) {
    r <- data.frame(scenario = sc, variant = x$variant[1], generation = x$generation[1])
    for (v in vars) {
      tt <- t.test(x[[v]], eq(ref, v))
      r[[v]] <- sprintf("%.3g [%.3g, %.3g]", mean(x[[v]]) - mean(eq(ref, v)), tt$conf.int[1], tt$conf.int[2])
    }
    r
  }))
  out <- out[order(match(out$variant, c("none", "evol", "jump")), out$generation), ]
  print(out, row.names = FALSE)
}
