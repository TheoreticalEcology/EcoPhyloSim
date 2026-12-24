#' @title Estimate of Conspecific Density Dependence
#' @description Estimates how the mortality of an individual depends on the number of its conspecific neighbors, from the data of \code{\link{getMortalityData}}.
#' @param simu a simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}, with at least two consecutive recorded generations (e.g. \code{generations = 1000:1005} in \code{\link{createCompletePar}})
#' @param which.result the results to use: \code{"all"} (default) or indices of results, in any order (duplicates are used once); at least two of them must be from consecutive generations. Unlike in other functions, the default is not the last result (\code{NULL}), because deaths are detected between results.
#' @param radius radius of the neighborhood, as in \code{\link{getMortalityData}} but at least 1 (with 0, \code{con} would always be 0); \code{NULL} (default) for the \code{negativeDDCut} of the simulation
#' @details The function fits the binomial GLM \code{died ~ con + factor(species)} to the census intervals of one generation between successive selected results, i.e. whether an individual died before the next generation, depending on the number of its conspecific neighbors \code{con}, with a separate intercept for each species. Longer intervals are not used, because more individuals die in them.
#'
#' \code{estimate} is the coefficient of \code{con} on the logit scale: positive values mean that mortality increases with the number of conspecific neighbors (negative density dependence), negative values that it decreases. To judge an estimate, compare it with a simulation without density dependence. Its standard error \code{se} is that of the GLM, which treats all observations as independent; it does not account for surviving individuals that appear in several intervals, or for neighbors that share their surroundings. For the relation between \code{estimate} and the parameters of the model, see the details of \code{\link{getMortalityData}}.
#'
#' With environmental filtering (\code{environment > 0}), \code{estimate} can be below 0 without any density dependence: individuals in suitable cells die less often, and conspecifics cluster in such cells; the intercepts of the species do not remove this. For such simulations, fit the model to the data of \code{\link{getMortalityData}} with the environmental fitness of the model as a covariate (see the examples).
#'
#' \code{estimate} and \code{se} are \code{NA} if the individuals of the one-generation intervals belong to fewer than two species, if all or none of them died, if the effect of \code{con} cannot be separated from that of the species (e.g. if \code{con} is the same for all individuals), or if the fit fails or gives a warning (e.g. if it does not converge, or if \code{con} separates the individuals that died from those that survived); the warnings are not shown.
#' @return A data frame with one row, an estimate pooled over all one-generation intervals of the selected results (not one row per result), and the columns \code{estimate}, \code{se} and \code{n} (number of observations, i.e. individuals times intervals).
#' @seealso \code{\link{getMortalityData}} for the data, e.g. for models with a random effect for individuals
#' @family species and traits
#' @example inst/examples/conspecificDD-help.R
#' @export
conspecificDD <- function(simu, which.result = "all", radius = NULL) {
  .assertSimu(simu)
  checkmate::assert_count(radius, positive = TRUE, null.ok = TRUE)
  results <- sort(unique(.whichResults(simu, which.result)))
  if (is.null(simu$Output[[results[1]]]$birthMat) && is.null(simu$Output[[results[1]]]$traitMat))
    stop("simu has no birth generations and no traits, which are needed to detect deaths (e.g. a simulation of NeutralMod()).", call. = FALSE)
  generations <- modelGenerations(simu$Model)[results]
  if (!any(diff(generations) == 1))
    stop("At least two of the selected results must be from consecutive generations, e.g. generations = c(1000, 1001).", call. = FALSE)
  sub <- simu
  sub$Output <- simu$Output[results]
  sub$Model$generations <- generations
  d <- getMortalityData(sub, radius = radius)
  d <- d[d$interval == 1, ]
  out <- data.frame(estimate = NA_real_, se = NA_real_, n = nrow(d))
  if (length(unique(d$species)) < 2 || length(unique(d$died)) < 2) return(out)
  fit <- tryCatch(stats::glm(died ~ con + factor(species), family = stats::binomial, data = d),
                  error = function(e) NULL, warning = function(w) NULL)
  if (is.null(fit)) return(out) # glm() warns if it does not converge
  coefficients <- summary(fit)$coefficients
  if ("con" %in% rownames(coefficients)) out[c("estimate", "se")] <- coefficients["con", c("Estimate", "Std. Error")]
  out
}
