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

![Phylogeny, mean traits and spatial distribution of the species of the simulation](Readme_files/figure-markdown_strict/unnamed-chunk-2-1.png)

    #Look at the species area relation
    sac(simu, nPlots = 100, plot= TRUE)

![Species-area curve of the simulation](Readme_files/figure-markdown_strict/unnamed-chunk-2-2.png)

### Contributing

Questions, bug reports and contributions are welcome. Please read the [contributing guidelines](CONTRIBUTING.md) before opening an issue or pull request, in particular the policy on AI-generated contributions (see also the [instructions for AI coding agents](AGENTS.md)).

[Legal notice / Privacy](https://florianhartig.github.io/impressum/)
