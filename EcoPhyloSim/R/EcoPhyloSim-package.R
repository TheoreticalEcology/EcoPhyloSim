#' @title EcoPhyloSim: Analysis of Phylogenetic and Biogeographic Patterns, Inferring Species Community Assembly
#' @name EcoPhyloSim
#' @aliases PhyloSim
#' @useDynLib EcoPhyloSim, .registration = TRUE
#' @description
#' This package simulates and analyzes species community assembly processes. It allows the user to implement different mechanisms of community assembly such as environmental filtering, competitive exclusion or dispersal limitation. These mechanisms can be combined or activated separately, which allows the user to identify biogeographic or phylogenetic patterns exclusively correlated with a certain mechanism or combination of mechanisms.
#' @details
#' A typical workflow has four steps:
#' \enumerate{
#'   \item Define the parameters of a simulation with \code{\link{createCompletePar}}.
#'   \item Run it with \code{\link{runSimulation}}, or run several parameter sets, optionally in parallel, with \code{\link{runSimulationBatch}}. The result is an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}} (or a list of them, class \code{\link{EcoPhyloSimList}}).
#'   \item Analyze and plot the results with the functions listed below.
#'   \item Summarize simulations with \code{\link{calculateSummaryStatistics}}, or create a reference table of parameters and summary statistics, e.g. for approximate Bayesian computation, with \code{\link{simulateReferenceTable}}.
#' }
#'
#' Main functions by group:
#' \describe{
#'   \item{Simulation}{\code{\link{createCompletePar}}, \code{\link{runSimulation}}, \code{\link{runSimulationBatch}}, \code{\link{simulateReferenceTable}}, \code{\link{NeutralMod}} (a simple neutral model in R)}
#'   \item{Plots}{\code{\link{plotSpatialPhylo}} (the same as \code{plot()} of a simulation), \code{\link{plotTraitDistribution}}, \code{\link{highlightLocalPhylo}}, \code{\link{rac}}, \code{\link{sac}}, \code{\link{plotPhylogeneticDispersion}}}
#'   \item{Species and traits}{\code{\link{getSpecies}}, \code{\link{specRich}}, \code{\link{getSpeciesTraits}}, \code{\link{getAverageTraits}}, \code{\link{traitSignal}}, \code{\link{traitDispersion}}, \code{\link{localPlots}}, \code{\link{getMortalityData}}, \code{\link{conspecificDD}}, \code{\link{expectedRichness}}}
#'   \item{Phylogeny}{\code{\link{collessImbalance}}, \code{\link{phyloReconstruct}}, \code{\link{phylogeneticDispersion}}, \code{\link{nullModel}} and \code{\link{calculatePhylogeneticDispersion}} (deprecated)}
#'   \item{Summary statistics}{\code{\link{calculateSummaryStatistics}}, \code{\link{simulateReferenceTable}}, \code{\link{spatialAggregation}}, \code{\link{sadFit}}, \code{summary()} of a simulation (see \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}})}
#' }
#'
#' The package has three vignettes: "EcoPhyloSim user guide" (\code{vignette("PhyloSimManual", package = "EcoPhyloSim")}), "EcoPhyloSim model: processes and community patterns" (\code{vignette("ModelDescription", package = "EcoPhyloSim")}) and "Model history: how simulation results changed between releases" (\code{vignette("ModelHistory", package = "EcoPhyloSim")}).
#'
#' @author Florian Hartig, Paul Bauche, Bingxue Wu
#' @importFrom grDevices colorRampPalette dev.size grey hcl.colors rgb
#' @importFrom graphics barplot hist image layout lines mtext par plot.new polygon rect text title
#' @importFrom stats cophenetic dist ecdf median na.omit quantile rmultinom sd setNames
#'
#' @example /inst/examples/phylosim-help.R
#'
"_PACKAGE"
## usethis namespace: start
## usethis namespace: end
NULL
