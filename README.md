# EcoPhyloSim

A model, provided as an R package, for the simulation of spatially
explicit biogeographical and phylogenetic data.

### Installation

You can install directly from gh, using the ‘remotes’ package;
this installs the release 0.3.2; for the development version, drop
`ref` and use `subdir = "EcoPhyloSim"` (the package folder was renamed
after 0.3.2):

    remotes::install_github(repo = "TheoreticalEcology/EcoPhyloSim", 
                             subdir = "PhyloSim",  
                             ref = "v0.3.2",
                             dependencies = T, 
                             build_vignettes = T)

    ?EcoPhyloSim
    browseVignettes("EcoPhyloSim")

### Example

The example uses the names of the development version; with release 0.3.2, use `runs` instead of `generations` and `rep` instead of `nPlots`.

    set.seed(123)
    library(EcoPhyloSim)

    # Define a parameter set
    par <- createCompletePar(x = 50, y = 50, dispersal = 1 , generations = 1000)

    # Run the model
    simu <- runSimulation(par)

    plot(simu)

![](Readme_files/figure-markdown_strict/unnamed-chunk-2-1.png)

    #Look at the species area relation
    sac(simu, nPlots = 100, plot= TRUE)

![](Readme_files/figure-markdown_strict/unnamed-chunk-2-2.png)

    ##    size sr.Mean sr.UpperCI sr.LowerCI
    ## 1     4    1.31       2.05       1.00
    ## 2    49    2.20       4.00       1.00
    ## 3   144    3.24       6.00       1.00
    ## 4   324    4.85       7.00       2.00
    ## 5   529    6.43       8.00       4.00
    ## 6   784    8.42      11.00       5.00
    ## 7  1156   10.64      13.00       8.95
    ## 8  1521   12.13      13.05      11.00
    ## 9  1936   13.11      14.00      12.00
    ## 10 2500   14.00      14.00      14.00

### Contributing

Questions, bug reports and contributions are welcome. Please read the [contributing guidelines](CONTRIBUTING.md) before opening an issue or pull request, in particular the policy on AI-generated contributions (see also the [instructions for AI coding agents](AGENTS.md)).
