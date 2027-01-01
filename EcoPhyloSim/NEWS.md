# EcoPhyloSim (development version)

This version simplifies the package before its CRAN release. Simulation results for a given seed are the same as in 0.3.3, and simulations saved with 0.3.1 or later still work, as do saved parameter lists that do not use removed options.

## Changes

* Simplified the interface by removing everything deprecated in 0.3.3 or earlier, including the ABC functions and the summary statistics "legacy". New names are in the table "Renamed functions and arguments" of version 0.3.3 below; `density` and `densityCut` are now `negativeDD` and `negativeDDCut`, and `useApTreeshape` of `collessImbalance()` and `strict` of `calculateSummaryStatistics()` were dropped (#203, #206, #212).
* Simplified running many simulations: `runSimulationBatch()` replaces `simulateReferenceTable()`, with the default `onError = "stop"` (#206):
  * Easier parameter studies: `pars` can be a data frame with one row per simulation, with the other parameters in `fixed`.
  * Clearer arguments: `statistics` (formerly `strip`) returns a table of statistics, and `saveSimulations` (formerly `backup`) saves each simulation to a folder. The new `keepSimulations = TRUE` also returns the simulations.
  * Errors are noticed earlier: all parameters are checked before the first simulation. `parallel` is no longer the second argument.
* Made the results of the analysis functions easier to combine: most data frames start with `result` and `generation`, and `rac()` and `sac()` have clearer column names (`rank`, `abundance`, `species`, and `area`, `richness`, `q95`, `q05`). Code that selects columns by position or old name must be adapted (#202, #212).
* Removed `plotPhylogeneticDispersion()` and its example data, because the result of `phylogeneticDispersion()` can be plotted directly, e.g. `boxplot(p ~ plotSize, data = d)` (#212).
* Completed the renaming of the classes: new simulations no longer have the second class "PhyloSim" or "PhylosimList"; use `inherits(simu, "EcoPhyloSim")`, or `inherits(simu, c("EcoPhyloSim", "PhyloSim"))` to include simulations saved before 0.3.3 (#212).
* Easier installation: spatstat is no longer needed, and fewer packages are suggested (#203, #206).

## Bug fixes

* Fixed wrong death counts in `getMortalityData()` and `conspecificDD()`, which missed deaths with `traitEvolution[1] = 0` and counted trait jumps at speciation as deaths; they now use the new matrix `birthMat` in `simu$Output`, which stores when each individual was born (#237).
* Fixed lost simulations in `runSimulationBatch()`, where saved simulations without a `scenario` overwrote each other, and parallel workers that kept running after an error (#206).
* Fixed missing bars in `plotTraitDistribution()` for bins with a single individual (#212).
* Fixed the call shown by `print()` and `summary()` of a simulation, which could not be run (#212).
* Improved error messages for wrong input, e.g. a list of simulations in a function for one simulation (#212, #241).

## Documentation

* Improved the overview figures of the user guide, which are easier to read and include the analysis functions added in 0.3.3 (#212).
* New package title and description, also shown by `citation("EcoPhyloSim")` and in `?EcoPhyloSim` (#212).
* The package has a logo, shown in the README, on the website and in `?EcoPhyloSim` (#246).

# EcoPhyloSim 0.3.3

This version corrects the simulation of local dispersal (#141), protracted speciation (#143) and fission (#208), makes simulations faster (#207) and gives functions and arguments consistent names (table below; the old names work with a deprecation warning in 0.3.3 and were removed afterwards). Simulation results change only in the corrected settings; with global dispersal and the environment acting on recruitment, results for a given seed differ, but not their distribution (#207). The vignette "Model history" compares the results of all releases.

## Renamed functions and arguments

| Old | New | In |
|---|---|---|
| `runs` | `generations` | `createCompletePar()`, `NeutralMod()`, `burnIn`, `simu$Model` |
| `airmat` | `envLayers` | `createCompletePar()` |
| `es()` | `expectedRichness()` | |
| classes "PhyloSim", "PhylosimList" | "EcoPhyloSim", "EcoPhyloSimList" | |
| `createPhylosimList()` | `createEcoPhyloSimList()` | |
| `getSpeciesTrait()` | `getSpeciesTraits()` | |
| `nullModel()`, `calculatePhylogeneticDispersion()` | `phylogeneticDispersion()` | |
| `runPhylosimAnalysis()` and the other ABC functions | `runSimulationBatch()` with `statistics` and the packages abc or abcrf (in 0.3.3: `simulateReferenceTable()`) | |
| `size`, `n` | `plotSize`, `nPlots` | `localPlots()`, `highlightLocalPhylo()` |
| `size`, `rep` | `plotSize`, `nPlots` | `sac()` |
| `localPlotSize`, `numberOfPlots`, `repetitions` | `plotSize`, `nPlots`, `nRep` | `nullModel()` |
| `plotlengths`, `plots`, `replicates` | `plotSize`, `nPlots`, `nRep` | `calculatePhylogeneticDispersion()` |
| `simulation` | `simu` | `calculateSummaryStatistics()` |
| `sim` | `simu` | `getSpecies()`, `getSpeciesTraits()` |
| `whichRun` | `which.result` | `getSpeciesTraits()` |
| `plot = "line"`, `plot = "bar"` | `type = "line"`, `type = "bar"` | `rac()` |
| `plot` | `type` | `plotSpatialPhylo()` |
| `verbose` | `progress` | `NeutralMod()` |
| `meanNodeAge` | `meanEdgeLength` | `calculateSummaryStatistics(statistics = "legacy")` |

## New features

* Improved tests for phylogenetic clustering: `phylogeneticDispersion()` can compare plots with neutral simulations (`null = "neutral"`), so that clustering caused by dispersal limitation alone is not mistaken for other processes. It replaces `nullModel()` and `calculatePhylogeneticDispersion()` (#204).
* More ways to analyze the simulated patterns: new functions `sadFit()`, `spatialAggregation()`, `traitSignal()`, `traitDispersion()` and `conspecificDD()`, with examples in the user guide (#205).
* Easier fitting of the model to data: `simulateReferenceTable()` returns parameters and summary statistics of many simulations, e.g. for ABC (#206, #212).
* More flexible trait evolution in `createCompletePar()`: traits can jump at speciation (`traitSpeciationJump`, #114), and their rate of change and pull to the species mean can be set (`traitEvolution`, `traitPull`, #220). With `burnIn`, trait-based density dependence can act sooner (#133, #229). The defaults keep the results unchanged.
* Better control of long runs: `runSimulation()` shows a progress bar and can be interrupted; `progress = FALSE` switches off messages (#212, #221).
* `expectedRichness()` also works for non-square grids (#124).

## Changed behavior

* Faster simulations: about 5 to 60 times with local dispersal and 5 to 25 times with density dependence (#207).
* Made summary statistics easier to use: `calculateSummaryStatistics()` returns a data frame, by default with the statistics explained in the vignettes ("descriptive"); the previous ones are available as "legacy" until version 0.4, and `strict` is deprecated (#139, #203, #212). `runSimulation(calculateSummaries = TRUE)` stores them in the last instead of the first result (#212).
* Made results easier to process: `getSpecies()`, `getSpeciesTraits()`, `getAverageTraits()`, `rac()`, `sac()` and `runSimulationBatch(strip = "summaries")` return data frames (`getSpecies()` a vector for one result), and `getSpecies()` and `getSpeciesTraits()` use the last result by default (#212).
* Made `rac()` consistent with `sac()`: `plot` is `TRUE` or `FALSE`, the new fourth argument is `type`, and `title` is now the fifth (#212).
* Improved the p-values of `nullModel()` and `calculatePhylogeneticDispersion()`, which can no longer be 0; some options were removed, and the legacy statistic `dispersion` changes (#204, #212).
* Made results easier to find: the elements of `simu$Output` are named after their generation, e.g. `simu$Output$gen1000`; old simulation objects still work (#92, #199, #212).
* Clearer output of `print()` and `summary()`, with a table for lists of simulations and a Colless index that does not grow with the number of species (#139, #212).
* Prepared `envLayers` (formerly `airmat`) for several environmental variables: lists and arrays are reserved for them and give an error (#185). Removed the unused `soilmat` (#111).

## Bug fixes

* Fixed local dispersal, where values of `dispersal` between multiples of 0.5 acted like the next lower multiple (#141).
* Fixed too rare speciation with `protracted > 0`, because offspring did not inherit the incipient state of their parent (#143).
* Fixed missing species with `fission`, where some speciation events did not create a new species; `fission = 2` now splits a species along its longer axis (#208).
* Fixed `expectedRichness()` (formerly `es()`), which was 1.5 to 1.7 times too high on small grids (#124).
* Fixed repeated species in `getAverageTraits(orderPhylo = FALSE)` (#200), and wrong values or unclear errors for some values of `which.result` (#212).
* Fixed plots: swapped axes and distorted maps (#211), hidden panel titles (#217), graphical parameters that stayed changed after an error (`plotSpatialPhylo()` and `plotTraitDistribution()` now return `NULL` instead of them), and an error in `plotTraitDistribution()` for a single species (#212).
* Fixed errors in `rejectionSample()` and `rejectionSamplePhylosimAnalysis()` with a single parameter or statistic (#201), and figures missing from the vignettes (#222).

## Documentation

* Easier access to the documentation with a package website, https://theoreticalecology.github.io/EcoPhyloSim/ (#238), and improved help with new examples and a page on the simulation object, `?"EcoPhyloSim-class"` (#212).
* Renamed the package folder in the repository to match the package name; use `subdir = "EcoPhyloSim"` in `remotes::install_github()` (#164).
* Updated the data sets `packageBehavior`, `pPD.pvalues` and `modelHistory`, so that the vignettes show the corrected model (#143).

# EcoPhyloSim 0.3.2

This version makes density dependence more flexible and corrects its strength, which changes results with `negativeDD > 0` (#144, #165). All results for a given seed differ from 0.3.1, because the model now uses R's random number generator (#14).

## New features

* More flexible density dependence in `createCompletePar()`: it can act between similar traits or within species (`negativeDDKernel`, `negativeDDWidth`), be positive (`positiveDD` and related arguments, experimental; partly also in `NeutralMod()`) or follow a user-defined response (`negativeDDResponse`, experimental) (@AndyEnvFr, #104, #108, #133, #144).
* Fitness can now act on recruitment, also combined with other processes, e.g. `fitnessActsOn = c("mortality", "recruitment")` (#165).
* Single failed simulations no longer stop a whole batch with `runSimulationBatch(onError = "NA")` (#158).
* `highlightLocalPhylo()`: titles can be changed with `title` (#180).

## Changes

* Clearer argument names: `density` and `densityCut` were renamed to `negativeDD` and `negativeDDCut`, also in `$Model` of the results; the old arguments give a deprecation warning (#144).
* Improved the combination of environment and density dependence, which are now multiplied instead of added; before, their effects canceled out in some settings (#144).
* Corrected the strength of density dependence, which was too weak, most with few neighbors (#144), and the choice of parents in `NeutralMod()` (#165).
* Improved reproducibility: results for a given seed no longer depend on the compiler's random number library (#14, #135).
* Simplified the interface: `callModel()` is no longer exported; use `runSimulation()` (#74).
* Prepared `citation("EcoPhyloSim")` for CRAN, so that it will give the DOI after a CRAN release (#30).

## Bug fixes

* Fixed a crash of R on Windows for trees with more than 23170 extant species (#168).
* Fixed unclear errors and misleading p-values of 0 for simulations or plots with a single species (#180, #186, #196).
* Fixed errors in `calculateSummaryStatistics()` on grids with fewer than 15 cells in x or y (#157) and in `nullModel(fun = "pd")` for a polytomy at the root (#176).
* Fixed empty squares in `plotPhylogeneticDispersion()` (#195) and overlapping tip labels in `plotSpatialPhylo()` and `highlightLocalPhylo()` (#180).
* Fixed the batch and ABC functions: one failed simulation removed the results of its whole chunk (#158), parallel workers could load another version of EcoPhyloSim (#190), and `chunkwiseCleanup()` removed simulations without a message (#191).

## Documentation

* Improved the vignette, now split into a user guide and a description of the model, both extended, e.g. with a chapter on fitting the model to data (#180).
* Made changes of the model traceable with the new vignette "Model history" and data set `modelHistory`, which compare the results of all releases (#180, #181).
* Updated the data sets `packageBehavior` (with other columns) and `pPD.pvalues` to the corrected model (#180).
* Improved the help, e.g. of `createCompletePar()` and `getMortalityData()` (#92, #143, #144).

# EcoPhyloSim 0.3.1

The package was renamed from PhyloSim to EcoPhyloSim because of a name clash with the archived CRAN package phylosim; class and function names are unchanged (#64). This version mainly fixes crashes and incorrect results.

## New features

* Easier large simulation experiments with `runPhylosimAnalysis()` and its helper functions, and fitting of the model by ABC with `rejectionSample()` and `rejectionSamplePhylosimAnalysis()` (#85).
* Easier access to species, traits and deaths with `getSpecies()`, `getSpeciesTrait()`, `getSpeciesTraits()` (#85) and `getMortalityData()` (@AndyEnvFr, #100).
* Environmental filtering can be made stronger or weaker with the new argument `nicheWidth` (@AndyEnvFr, #103, #138).
* More summary statistics in `calculateSummaryStatistics()`, for any result (`which.result`) and with an option for missing values (`strict`) (#85, #126, #134).
* New data set `packageBehavior`, which shows how the outputs of the model respond to its parameters (#136).

## Changes

* Brought `NeutralMod()` closer to `runSimulation()`: it has the same argument names, local dispersal and density dependence, new defaults and returns a `PhyloSim` object (#112, #81).
* Invalid parameters now give a clear error instead of wrong results or a crash, e.g. `density` > 1, `specRate` > `x * y`, kernels wider than the grid, or fitness acting on reproduction with global dispersal, which is not implemented (#85, #96, #98, #101, #118, #150, #152); also in `localPlots()` (#118, #119, #151).
* Smaller phylogenies in long runs: with `prunePhylogeny = TRUE` (the default), they contain only the extant species, and node ages change slightly (#147). `collessImbalance()` and `summary()` also use only extant species by default (#117).
* Removed the Leipzig model, which did not work, and `type = "Rneutral"` (#112).
* Followed R's conventions in `plot()`, `print()` and `summary()`, whose first argument is now `x` or `object`, so `plot(simu = s)` no longer works (#113).
* Made results easier to trace: `$Model` contains the values of `density` and `environment` instead of `TRUE`/`FALSE` (#91, #118).
* Improved `runSimulationBatch()`: errors in parallel runs are no longer hidden, `strip = "summaries"` also works without parallelization, and `backup = TRUE` saves one file per scenario (#106).
* Improved the default plot sizes of `sac()`, which are log-spaced and fit into the grid (#115, #151).
* Improved the colors of `plotSpatialPhylo()` and `plotTraitDistribution()`, which are colorblind-safe and the same in both plots (#156).
* Easier installation without the archived packages kulife, apTreeshape and PhyloMeasures; the statistic `dispersion` is therefore stochastic, and `useApTreeshape` of `collessImbalance()` is deprecated (`FALSE` no longer returns the normalized index) (@melina-leite, #89). Other dependencies also changed, and R (>= 4.1.0) is required (#113, #167, #170).
* The license is now GPL (>= 3), and contributors are acknowledged in `DESCRIPTION` and `CONTRIBUTORS.md` (#136). `citation("EcoPhyloSim")` gives the URL of the repository (#30).

## Bug fixes

Fixes that change simulation results or phylogenies:

* Fixed individuals that became their own parent with global dispersal (#81).
* Fixed fission, which assigned the wrong individuals to the new species (#85).
* Fixed the environment on non-square grids, where `airmat` was assigned to the wrong cells (#122), and its default gradient for odd `x` (#142).
* Fixed phylogenies that were cut off or contained extinct lineages (#82, #97, #105, #140, #147), or differed between runs with the same `seed` (#135).

Fixes that change statistics:

* Fixed several statistics of `calculateSummaryStatistics()`: `varPart_2` (#113), the Clark-Evans index `ce` (#163), gamma for trees with polytomies (#169) and all statistics with several values in `runs` (#134); `envSorting` replaces `envIntercept`, `env` and `envSqr`, which could fail (#126).
* Fixed the p-values of `nullModel()` and `calculatePhylogeneticDispersion()`, which compared communities of different size (#132, #136).
* Fixed `sac()`, which used the first instead of the last result (#113), and errors and swapped axes in `localPlots()` and `sac()` (#151).

Other fixes:

* Fixed crashes of R and high memory use with large grids, large phylogenies, several values in `runs` or invalid input (#13, #94, #105, #118, #140, #149, #168).
* Fixed errors in `rac()`, `sac()` and `calculatePhylogeneticDispersion()` with several results (#113, #131, #151), and in `localPlots()` with `n = 1` (#116).
* Fixed the installation from GitHub (#102) and smaller problems in `getAverageTraits()`, `plotTraitDistribution()`, `summary()`, messages and the example data sets (#113, #128, #153, #155, #156).

## Documentation

* Improved the vignette, now in HTML and with a quick start and a chapter that compares the behavior of the model with theory (#77, #99, #136), and corrected and extended the help pages (#85, #87, #92, #96, #113, #118, #122, #141).

# EcoPhyloSim 0.3

Code from October 2017, released on GitHub in January 2024. This version was used for the simulations in Hurlbert et al. (2026, <https://doi.org/10.1093/sysbio/syag050>). The entries for 0.3 and 0.2 were added later from the release notes and the commit history, and list only the main changes.

* More ways of speciation in `createCompletePar()`: fission (`fission`), protracted speciation (`protracted`) and a fitness advantage of young species (`redQueen`, `redQueenStrength`).
* Simulations can use a user-defined environment (`airmat`).
* Easier comparison of simulations with the new function `calculateSummaryStatistics()`.
* Improved `localPlots()` and `sac()`, which can use nested plots. Plot sizes are now edge lengths instead of areas, also in `nullModel()` and `highlightLocalPhylo()`, and the argument `area` of `sac()` was renamed to `size`.
* More options for phylogenies: they are bifurcating by default (`convertToBinaryTree`), and `prunePhylogeny = FALSE` returns them unpruned. `collessImbalance()` can drop extinct species, and its index is no longer normalized by default (`norm`).
* Fixed an error in `localPlots(community = TRUE)`, which also stopped `nullModel()`, `calculatePhylogeneticDispersion()` and `highlightLocalPhylo()`.
* Fixed memory leaks.

# EcoPhyloSim 0.2

First version released on GitHub (January 2016), under the former name PhyloSim. It simulates community assembly with environmental filtering, competition and dispersal limitation, and analyzes the results, e.g. with species-area and rank-abundance curves and tree imbalance.
