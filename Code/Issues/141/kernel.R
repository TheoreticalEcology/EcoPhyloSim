# #141: properties of the discrete dispersal kernel under three rules for the
# cutoff R and the kernel scale delta (weights exp(-d / delta) on the cells with
# d <= R, without the own cell), for dispersal from 0.5 to 3 on a 0.001 grid:
#   master:  R = floor(2 * dispersal), delta = R / 2 (before the fix)
#   ceiling: R = ceiling(2 * dispersal), delta = dispersal (suggested in the issue)
#   new:     R = 2 * dispersal, delta = dispersal (chosen)
# Prints the largest jump in mean dispersal distance between neighbouring values
# and, for the ceiling rule, the largest weight share beyond 2 * delta.
# Pure R, no package needed; R 4.6.2, a few seconds.
kernel <- function(R, delta) {
  g <- expand.grid(i = -ceiling(R):ceiling(R), j = -ceiling(R):ceiling(R))
  d <- sqrt(g$i^2 + g$j^2)
  d <- d[d > 0 & d^2 <= R^2 + 1e-9]
  w <- exp(-d / delta)
  c(mean = sum(w * d) / sum(w), beyond = sum(w[d > 2 * delta + 1e-9]) / sum(w))
}
disp <- round(seq(0.5, 3, by = 0.001), 3)
rules <- list(master = function(s) c(floor(2 * s + 1e-9), floor(2 * s + 1e-9) / 2),
              ceiling = function(s) c(ceiling(2 * s - 1e-9), s),
              new = function(s) c(2 * s, s))
res <- lapply(rules, function(r) t(sapply(disp, function(s) do.call(kernel, as.list(r(s))))))
print(sapply(res, function(m) max(abs(diff(m[, "mean"])))))           # largest jump in mean distance
print(sapply(res, function(m) all(diff(m[, "mean"]) >= -1e-12)))      # mean never decreases
cat("ceiling, max share beyond 2 * delta:", max(res$ceiling[, "beyond"]), "\n")
cat("ceiling, mean distance at 1.00 and 1.01:", res$ceiling[disp %in% c(1, 1.01), "mean"], "\n")
