# Logo of the package

A dandelion whose branches form a phylogeny; its seeds (species) disperse over a landscape. The drawing is schematic, not the output of a simulation.

| File | Created by | Used for |
|---|---|---|
| `EcoPhyloSim/man/figures/logo.svg` | `logo.R` | README and website; part of the package |
| `EcoPhyloSim/pkgdown/favicon/favicon.svg` | `logo.R` | favicon of the website, simplified for small sizes |
| `favicon.ico`, `*.png` in the same folder | `favicons.py` | bitmap versions of the favicon |
| `site.webmanifest` in the same folder | by hand | file that pkgdown links to together with the favicons |

To change the logo, change the script and run, from the root of the repository:

    Rscript Code/Logo/logo.R path/to/Lato-Bold.ttf
    python Code/Logo/favicons.py path/to/msedge

The name is set in Lato Bold 1.104 (Łukasz Dziedzic, SIL Open Font License 1.1) and stored as outlines, so the font is needed only to run the script. pkgdown looks for the favicons in `EcoPhyloSim/pkgdown/favicon/`; if they were missing there, a local build of the website would create others from the logo with an online service.
