# Scripts that create the data sets of the package

The data sets in `EcoPhyloSim/data/` are created by the scripts in this folder
(the three older example simulations only partly, see the table) and are not edited by
hand: to change one, change its script; a maintainer rebuilds the data set
(`modelHistory` and `packageBehavior` only with new runs of releases, see
[model-behavior/README.md](model-behavior/README.md)). This folder is not
included in the package that users install (it is excluded in
`EcoPhyloSim/.Rbuildignore`).

| Data set | Content | Created by |
|---|---|---|
| `modelHistory` | behavior of all versions of the model and the changes between them (vignette "Model history") | `EcoPhyloSim/data-raw/model-behavior/makeData.R` |
| `packageBehavior` | patterns that emerge in the current version (vignette "EcoPhyloSim model") | `EcoPhyloSim/data-raw/model-behavior/makeData.R` |
| `simu.envcom.local`, `simu.neutral.local`, `simu.neutral.global` | example simulations | simulated with `runSimulation()` of an early version (no script in the repository); names updated to version 0.3.3 with `EcoPhyloSim/data-raw/exampleSimulations.R` |

`nicheConservatism.R` creates a table that is not a data set of the package but
is read directly by the vignette "EcoPhyloSim model" (section "Trait evolution
and niche conservatism"), `EcoPhyloSim/vignettes/nicheConservatism.csv`. It is
run again for each release (see Release in
[model-behavior/README.md](model-behavior/README.md#release)).

## Folders

- [`model-behavior/`](model-behavior/README.md): simulations that document how
  the model behaves and how its behavior changes between versions, and the
  table of model changes (`changes.csv`) that pull requests changing results or
  the meaning of arguments must update; its `runs/` holds the committed
  summaries of the release runs.
- `cache/` (ignored by git): local leftovers of earlier runs.

## Adding a data set

Put its script into a folder here (a new one if it fits none), describe it in
that folder's `README.md` (what it creates, how to run it, how long it takes,
which outputs are not kept in git) and in the table above, and document the data
set in `EcoPhyloSim/R/data-documentation.R` with `@source` naming the script. See
also the [pull request workflow](../../CONTRIBUTING.md#pull-request-workflow).
