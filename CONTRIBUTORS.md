# Contributors

People who contributed to EcoPhyloSim (formerly PhyloSim), with their role in the
package `DESCRIPTION` (`aut` = author, `ctb` = contributor) and their main
contributions. Substantial contributions are added here, see
[Attribution and authorship](CONTRIBUTING.md#attribution-and-authorship).

| Name | GitHub | Role | Period | Main contributions |
|---|---|---|---|---|
| Florian Hartig | @florianhartig | aut, cre | 2014– | Maintainer |
| Paul Bauche | @Paul-Bauche | aut | 2014–2015 | Original model, including input and output; master thesis on the model (Freiburg 2014) |
| Bingxue Wu | @BingxueWu | aut | 2026– | Fixes of check problems and help pages (#113), user-defined niche width (#138, based on #103), Colless index of extant species (#137), fixes of the phylogeny output (#127) |
| Stefan Paul | @stefan-paul | ctb | 2015–2016 | C++ grid and phylogeny code, `localPlots()`, vignette |
| Betim Musa | @betim1988 | ctb | 2015 | C++ core of the model and R wrapper for `callModel()` |
| Tankred Ott | @TankredO | ctb | 2017 | Analysis pipeline (`runPhylosimAnalysis()`, removed in #242), summary statistics, C++ grid and phylogeny code |
| Christian Buschbeck | @christianbuschbeck | ctb | 2015 | XML input with the pugixml library (removed in #170), vignette and its figures |
| Melina de Souza Leite | @melina-leite | ctb | 2026 | Replacement of archived dependencies (#89, in #113), conversion of the vignette to R Markdown, README |
| Andrea Ingrosso | @AndyEnvFr | ctb | 2025–2026 | `getMortalityData()` (#100), user-defined niche width (#103), Gaussian kernel and positive density dependence (#104, #108, #172); master thesis on density dependence (Freiburg 2025) |

Further contributions (not listed in `DESCRIPTION`):

- Annika Groß (@annikagrosz, 2025): bug fix for `fitnessActsOn` and help texts.
- @D-Maar (2024, commits as rajoma-02): conversion of the package help to roxygen (#87).
