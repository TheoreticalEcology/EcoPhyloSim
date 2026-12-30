# Contributing to EcoPhyloSim

Contributions to EcoPhyloSim are welcome! This document describes how to contribute effectively and what to expect from the process. Tasks of the EcoPhyloSim team (maintainers and collaborators with write access to this repository) are described in [Maintaining EcoPhyloSim](MAINTAINING.md).

## Ways to contribute

### Asking for help and reporting issues

EcoPhyloSim is open-source software, and in the spirit of open source, questions and answers should be public, so that other people can profit from them as well. Please ask questions, report problems and suggest features on the [EcoPhyloSim issue tracker](https://github.com/TheoreticalEcology/EcoPhyloSim/issues), after searching the existing issues. If you have concerns posting to a public forum, you can also write to the maintainer by e-mail (run `maintainer("EcoPhyloSim")` in R to get the address).

It is easier to help you if your question is well structured. Typically, it contains:

1. the motivation of the study,
2. your EcoPhyloSim code as you execute it (e.g., the parameters passed to `createCompletePar()`),
3. EcoPhyloSim results / error messages, and the output of `sessionInfo()`,
4. your question.

For problems and errors, please always include a minimal reproducible example: code that runs as is in a fresh R session and shows the problem. See [How to make a great R reproducible example](https://stackoverflow.com/questions/5963269/how-to-make-a-great-r-reproducible-example) and the [reprex](https://cran.r-project.org/package=reprex) package. Keep simulations small and fast (small grid, few generations) and set a seed. Problem reports without a reproducible example may be closed.

Please write issues so that they are understandable without earlier discussions. If you have already diagnosed the problem or have ideas for a fix, including that analysis is very helpful. You are also welcome to comment on existing issues, for example by adding examples or proposing solutions.

### Submitting pull requests

Please open or comment on an issue before you start working on a pull request, so that the approach can be discussed before you invest time in an implementation. This avoids situations where a pull request cannot be merged because of design conflicts that could have been resolved earlier. This applies in particular to changes of the simulation model (C++ code in `EcoPhyloSim/src/`), which change the results of existing simulations. Only trivial fixes (e.g., typos or a factual error in the documentation) can go directly to a pull request. See [Pull request workflow](#pull-request-workflow) below.

## Policy on AI-generated contributions

This policy applies to contributors outside the EcoPhyloSim team; only the disclosure of AI use (last paragraph) applies to everyone.

**Issues, pull requests and comments created autonomously by AI agents or automated tools will not be accepted.** They will be closed or deleted without review.

The maintainer must be able to understand, evaluate, and take long-term responsibility for every change integrated into EcoPhyloSim. AI-generated code frequently appears correct but introduces subtle errors that are difficult to detect without deep familiarity with the codebase, and the burden of reviewing such contributions falls disproportionately on the maintainer. For a scientific simulation model where correctness is critical, this risk is not acceptable.

This policy covers issues, pull requests and comments submitted autonomously by AI agents, as well as contributions where the submitter does not have a full, independent understanding of the proposed changes. Having a tool post a contribution at your explicit request, after you have checked its content, does not count as autonomous.

Using AI tools as a personal aid during development is a matter of individual choice. However, any contribution must be authored and understood by a human who can explain, defend, and iterate on the proposed changes.

If you are unsure whether your contribution complies with this policy, ask yourself: can you explain every line of your proposed change and its consequences for the rest of the codebase? If not, please do not submit it as a pull request — an issue describing the problem or idea is a better starting point.

For everyone, including the EcoPhyloSim team: if AI tools wrote substantial parts of your code or text, please end the description of your new issue or pull request with a line `---` followed by `<sub>🤖 This contribution was supported by AI assistance and reviewed by the author before posting.</sub>`. Squash commit texts end with the same sentence as plain text; comments and other commits need no such note. Instructions for AI coding agents, including those used by the EcoPhyloSim team, are in [AGENTS.md](AGENTS.md).

## Pull request workflow

`master` is the development branch; releases are tagged on `master` (e.g., `v0.3`). There are no separate development or release branches.

- Members of the EcoPhyloSim team create branches in this repository; other contributors work in a fork, where the branch name is up to them.
- Every branch in this repository addresses at least one issue (except trivial fixes, see [Submitting pull requests](#submitting-pull-requests)). Create it from `master` and name it as follows, with `-` as separator and `<shortName>` in lowerCamelCase:
  - one issue: `i<issue number>-<shortName>`, e.g., `i115-sacLogSpacing`.
  - several closely related issues: `i<n1>-<n2>-<shortName>`, e.g., `i157-158-smallGridsFailedRuns`.
  - trivial fixes without an issue: `<shortName>`, e.g., `fixTypoVignette`.
- Keep each pull request focused on one issue, or on several closely related issues for the same release, and open it against `master`. Do not split one issue across several pull requests; follow-up work gets a new issue.
- Keep the diff small: no unrelated reformatting (indentation, line endings, whitespace) or refactoring, and reuse existing helper functions instead of duplicating logic. If reformatting is needed, it goes into a separate pull request without other changes.
- Never commit compiled files (`.o`, `.so`, `.dll`), other build output, rendered documents (e.g., HTML, PDF) or raw simulation output that is easy to regenerate; list them in `.gitignore` and do not remove existing entries. Small derived results that the package, vignettes or reports read (e.g., `EcoPhyloSim/data/`, `EcoPhyloSim/data-raw/model-behavior/runs/`) may be committed. The data sets in `EcoPhyloSim/data/` are created by scripts in `EcoPhyloSim/data-raw/` (see the table in its [README](EcoPhyloSim/data-raw/README.md)); change the script, not the `.rda` file.
- If a change alters simulation results or the meaning of arguments, add it to `EcoPhyloSim/data-raw/model-behavior/changes.csv` (see "When a pull request changes the model" in the [README there](EcoPhyloSim/data-raw/model-behavior/README.md)).
- Scripts and results that are not part of the package, such as reprexes for issues, go to `Code/` (see `Code/README.md`).
- Once the approach is agreed in the issue, open the pull request early, as a draft if the work is not finished yet, so that work in progress is visible and linked to its issues. If the work is abandoned, close the pull request with a short explanation.
- A pull request or commit that resolves an issue should contain `Fixes #115` or `Closes #115` (with your issue number) in its description or commit message, so that GitHub closes the issue automatically when it is merged into `master`. For several issues, repeat the keyword for each, e.g., `Fixes #115, fixes #116`.
- The pull request description has the following sections; keep it short, details belong in the issues:

  ```markdown
  **Problem addressed:** one or two sentences, with references to the issues

  **Changes**
  - one short bullet per change, naming the function or argument, what it did before (what users saw) and what it does now, with "Fixes #n" for each issue it resolves

  **Open problems**
  - list (or "none")

  **Checks and tests**
  - what was checked and which tests were added (and whether they fail without the change); what was not checked
  ```

  Pull requests from contributors outside the EcoPhyloSim team are reviewed before they are merged.
- Titles of issues and commit subject lines are short plain text (ideally under 70 characters, no backticks) naming the function or area and the problem or change, so that a list of titles is understandable without opening them, e.g., "sac(): default plot sizes are not log-spaced"; avoid vague titles such as "Small fixes" or "Revisions to X".
- In commit messages, separate the body (if any) from the subject line by an empty line.
- Pull request titles are short plain text stating the general idea, without issue numbers, e.g., "Fixes to grouping calculations".
- After the merge, branches in this repository are deleted automatically.

## Code and documentation standards

EcoPhyloSim is an R package with a simulation model in C++ (via Rcpp); the package itself is in the subfolder `EcoPhyloSim/`. Please follow these conventions for new and changed code (some existing code does not yet follow them):

- Use meaningful names; function and variable names in lowerCamelCase. Accessor functions start with `get` (e.g., `getSpecies()`, `getSpeciesTraits()`).
- Help files and `NEWS.md` are written in American English; parameter descriptions start in lower case.
- Code that addresses a specific problem described in an issue and is not self-explanatory gets a short comment with the issue number and, if it fits in a few words, the problem it solves, e.g., `# fixes #115 (log-spaced plot sizes)`. Use such comments sparingly, typically in one or two places per issue.

### Documentation and examples

- Update the help pages, examples, vignettes and NEWS affected by a change in the same pull request; new exported functions need a `\value`, an example and links to related functions (`@family` or `@seealso`).
- New or changed functions should include roxygen2 documentation. The help files in `EcoPhyloSim/man/` and `EcoPhyloSim/NAMESPACE` are generated from it; do not edit them by hand, but run `devtools::document("EcoPhyloSim")` from the repository root, and commit only the changes that belong to your change.
- Examples always go into a separate file in `EcoPhyloSim/inst/examples/`, named after the R file that contains the function, and are included in the roxygen block with `@example`, e.g., `#' @example inst/examples/plotSAC-help.R` for `sac()` in `EcoPhyloSim/R/plotSAC.R`. Do not write examples directly in the roxygen block with `@examples`. Examples must run in a few seconds; wrap longer ones in `\donttest{}`.

### C++ code

- The simulation model is in `EcoPhyloSim/src/`. Print with `Rcpp::Rcout` (and `Rcpp::Rcerr`), never with `std::cout`, `std::cerr` or `printf`; signal errors with `Rcpp::stop()`, never with `exit()` or `abort()`.
- `EcoPhyloSim/src/RcppExports.cpp` and `EcoPhyloSim/R/RcppExports.R` are generated: after changing an `// [[Rcpp::export]]` function, run `Rcpp::compileAttributes("EcoPhyloSim")`. `EcoPhyloSim/src/RcppExportsIni.c` registers the exported C++ functions and is maintained by hand: if one is added or its number of arguments changes, update both the `SEXP` declaration and the count in `CallEntries`.
- Changes to the model that change simulation results, even for the default parameters, must be stated in the pull request description (and, as every user-visible change, in `NEWS.md`).
- `NeutralMod()` (`EcoPhyloSim/R/neutralModelR.R`) follows the general rules of the C++ model, except for the differences listed in its help. If you change such a rule (e.g., which individual can be the parent of a new one), update `NeutralMod()`, its help and its tests in the same pull request.
- The model recomputes stored densities only when they are read: code that changes the occupant, species or competition marker of a cell must call `Landscape::densityUpdate()` for it; a build with `-DECOPHYLOSIM_CHECK_DENSITY` (e.g. `PKG_CPPFLAGS = -DECOPHYLOSIM_CHECK_DENSITY` in a separate file passed with `R_MAKEVARS_USER`, and `R CMD INSTALL --preclean`) stops when a stored density is outdated.
- With global dispersal and the environment acting on recruitment, parents are proposed from bins of their environmental trait: all fitness terms on recruitment must lie between 0 and 1; `binnedParent()` stops if it meets a fitness above its bound.
- Random numbers come from a copy of R's Mersenne-Twister that is synchronized with R only while an `RNGSync` object exists; a new exported C++ function that draws random numbers must create one first.

### Tests and checks

- If your contribution changes or adds functionality, please include or update tests in `EcoPhyloSim/tests/testthat/`. Tests should check behavior that matters, not cosmetic details, and should be fast; mark slow tests with `skip_on_cran()`. Model changes should be tested with a fixed seed. `test-reproducibility.R` compares results of small simulations with stored snapshots; if a change intentionally changes them, check the differences and accept them with `testthat::snapshot_accept("reproducibility", path = "EcoPhyloSim/tests/testthat")`. `test-analysisSnapshots.R` does the same for the values returned by several analysis functions; if a change only changes an interface, adapt the calls in this test, not its snapshot. `test-reproducibility.R` also compares MD5 hashes of the complete output of the C++ model; a change meant to keep results (e.g., to make the model faster) must pass them unchanged, and can be compared over longer runs with `Code/Development/identity.R`. Technical tests that need packages that are not dependencies, or take too long, go into `Code/Tests/` and are run by hand.
- Tests, examples and the vignettes use at most 2 cores (e.g., `runSimulationBatch(..., parallel = 2)`), never `parallel = TRUE` or `"auto"`, as required by CRAN.
- A CRAN release is planned, so `R CMD check --as-cran` should be clean; a pull request must not add ERRORs, WARNINGs or NOTEs. `R CMD check` runs on pull requests to `master` (GitHub Actions; for first-time contributors after approval by the EcoPhyloSim team) and must pass. Locally, it is usually sufficient to run the tests related to your change, e.g., `testthat::test_file("EcoPhyloSim/tests/testthat/test-runSimulation.R")` after `devtools::load_all("EcoPhyloSim")`.

### Dependencies

- Discuss new dependencies in an issue first. Prefer base R or packages already in `EcoPhyloSim/DESCRIPTION`; packages used only in optional functions go into `Suggests` and are checked with `requireNamespace()`. Do not call `library()` or `require()` in package code.

### NEWS

- `EcoPhyloSim/NEWS.md` must always be updated: every pull request or commit with a user-visible change to the package adds, in the same pull request or commit, a short (ideally one-line) entry under the matching subheading (New features, Changes, Bug fixes, Documentation) of the topmost version heading (no entry for bugs introduced after the last release), ending with the issue or pull request number(s) if there are any, e.g., ``* Default plot sizes in `sac()` are log-spaced, as documented (#115).`` For substantial contributions from outside the EcoPhyloSim team (see [Attribution and authorship](#attribution-and-authorship)), add the author's GitHub username first, e.g., `(@user, #115)`. Entries say what was improved or fixed and why, not only what the state is now; breaking changes name what users must adapt.

## Attribution and authorship

Contributors who make substantial contributions to EcoPhyloSim will be acknowledged by name in `EcoPhyloSim/NEWS.md` and/or as contributors in `EcoPhyloSim/DESCRIPTION`, and listed in [CONTRIBUTORS.md](CONTRIBUTORS.md). Substantial contributions include, but are not limited to: adding a new model mechanism or a meaningful new function or test, identifying and fixing a non-trivial bug, or making significant improvements to the documentation or vignette.

Minor corrections such as fixing typos, correcting punctuation, or making small formatting adjustments do not typically result in named acknowledgement, as is standard in open-source scientific software. If you are uncertain whether a planned contribution would qualify, you are welcome to ask in the relevant issue.
