# #204: null communities for the metrics of phylogeneticDispersion(metric = ...).
# Question: which null communities should MNTD and PD use in step 1? Options:
#   (a) "multinomial": null communities with the number of individuals of the plot,
#       drawn from the whole grid (the null model of MPD and nullModel());
#   (b) "richness": null communities with the number of species and the abundances of
#       the plot, species drawn one after another in proportion to their abundance.
# In neutral simulations, the share of plots with p < 0.05 should be about 5% with the
# neutral null model, and with global dispersal also with the metacommunity null model.
# Decision: (b) for MNTD and PD, (a) for MPD (unchanged). Results are at the end.
# Run from the repository root with the package of this commit (R 4.6.2, picante 1.8.4); one core, about 2 minutes.
suppressMessages(devtools::load_all("EcoPhyloSim", quiet = TRUE))
ns <- asNamespace("EcoPhyloSim")
metrics <- c("mpd", "mntd", "pd")
step1 <- function(s) { set.seed(1); ns$.metricSes(s$Output[[1]], 10, 20, 100, TRUE, metrics) }
report <- function(label, st) {
  # neutral null model: each simulation compared with the other 19 (leave one out)
  pn <- lapply(seq_along(st), function(i) {
    ref <- do.call(rbind, st[-i])
    unlist(lapply(metrics, function(m) {
      r <- ref$sesMetacommunity[ref$metric == m]
      ns$.rankP(st[[i]]$sesMetacommunity[st[[i]]$metric == m], r[!is.na(r)])
    }))
  })
  all <- do.call(rbind, st)
  all$pNeutral <- unlist(pn)
  for (m in metrics) {
    d <- all[all$metric == m, ]
    cat(sprintf("  %-12s %-5s metacommunity: %5.1f%%   neutral: %5.1f%%   mean sesMetacommunity: %6.2f\n", label, m,
                100 * mean(d$pMetacommunity < 0.05, na.rm = TRUE), 100 * mean(d$pNeutral < 0.05, na.rm = TRUE),
                mean(d$sesMetacommunity, na.rm = TRUE)))
  }
}
for (disp in list(1, "global")) {
  seed0 <- if (identical(disp, 1)) 100 else 200
  sims <- lapply(1:20, function(i) runSimulation(createCompletePar(x = 30, y = 30, dispersal = disp, generations = 1000,
                                                                   seed = seed0 + i), progress = FALSE))
  cat("\nNeutral model, 30 x 30 cells, 1000 generations, dispersal =", disp, ", 20 plots of 10 x 10 cells, p < 0.05:\n")
  report("(b) richness", lapply(sims, step1))
  orig <- ns$.metrics
  unlockBinding(".metrics", ns)
  assign(".metrics", function() { x <- orig(); x$mntd$null <- x$pd$null <- "multinomial"; x }, envir = ns)
  report("(a) multin.", lapply(sims, step1))
  assign(".metrics", orig, envir = ns)
  lockBinding(".metrics", ns)
}

# Results (picante 1.8.4, R 4.6.2), share of plots with p < 0.05 and mean sesMetacommunity:
# dispersal = 1        metacommunity   neutral   mean ses
#   mpd                     52.7%        5.0%     -3.05
#   mntd (b) richness        3.4%        5.0%      0.09
#   pd   (b) richness       11.7%        5.0%     -0.26
#   mntd (a) multinomial     7.3%        4.7%      2.38
#   pd   (a) multinomial    67.6%        5.5%    -10.40
# dispersal = "global"
#   mpd                      4.5%        4.7%      0.01
#   mntd (b) richness        0.5%        5.5%      0.05
#   pd   (b) richness        0.0%        5.0%      0.14
#   mntd (a) multinomial     4.7%        5.0%     -0.07
#   pd   (a) multinomial     0.8%        5.8%      0.05
# With (a), the plots of dispersal-limited simulations have fewer species than the null
# communities, so PD looks strongly clustered and MNTD overdispersed (mean ses -10.4 and
# +2.4); (b) removes most of this. With global dispersal, the grids have only 3 to 13
# species and the plots about two thirds of them, so many null communities of (b) have
# the value of the plot; the rank p-value counts them as smaller or equal and is
# conservative (median p of PD 0.94). The neutral null model is calibrated for all
# metrics and both null communities.
