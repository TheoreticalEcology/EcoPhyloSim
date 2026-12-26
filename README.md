# EcoPhyloSim <img src="EcoPhyloSim/man/figures/logo.svg" align="right" height="200" alt="EcoPhyloSim logo" />

EcoPhyloSim is an R package that simulates the ecological and
evolutionary dynamics of a species community on a spatial grid.
Individuals die and are replaced by the offspring of other individuals,
which inherit their parent’s traits with random changes, and new species
arise by speciation. By default, the model is neutral (all individuals
are equivalent whatever their traits), with global dispersal; local
dispersal, environmental filtering and density dependence can be
switched on separately or combined. Each simulation returns the spatial
distribution of the species, their traits and their phylogeny, and the
package has functions to plot and analyze them.

Help pages and vignettes of the released version:
<https://theoreticalecology.github.io/EcoPhyloSim/>

### Installation

You can install the package from GitHub with the package ‘remotes’. This
compiles C++ code, which needs
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows and
the Command Line Tools on macOS. Building the vignettes also needs
Pandoc, which is included in RStudio. The code below installs the release
0.3.3; for the development version, drop `ref`:

    remotes::install_github(repo = "TheoreticalEcology/EcoPhyloSim", 
                             subdir = "EcoPhyloSim",  
                             ref = "v0.3.3",
                             dependencies = TRUE,
                             build_vignettes = TRUE)

    library(EcoPhyloSim)
    ?EcoPhyloSim
    browseVignettes("EcoPhyloSim")

### Example

    set.seed(123)
    library(EcoPhyloSim)

    # Define a parameter set
    par <- createCompletePar(x = 50, y = 50, dispersal = 1 , generations = 1000)

    # Run the model
    simu <- runSimulation(par)

    plot(simu)

![Phylogeny, mean traits and spatial distribution of the species of the simulation](Readme_files/figure-markdown_strict/unnamed-chunk-2-1.png)

    # Look at the species-area relation
    sac(simu, nPlots = 100)

![Species-area curve of the simulation](Readme_files/figure-markdown_strict/unnamed-chunk-2-2.png)

### Contributing

Questions, bug reports and contributions are welcome. Please read the [contributing guidelines](CONTRIBUTING.md) before opening an issue or pull request, in particular the policy on AI-generated contributions (see also the [instructions for AI coding agents](AGENTS.md)).

[Legal notice / Privacy](https://florianhartig.github.io/impressum/)
