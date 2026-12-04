# Technical tests run by hand

Tests of the package that are not part of its test suite, because they need packages that are not dependencies or take too long; they are not run on CRAN or in GitHub Actions. They run with the current version of the package, and a change of the package that breaks them also updates them. Each script says in its header what it checks and how it is called.

| File | Content |
|---|---|
| `treestats-check.R` | compares the Colless index and the gamma statistic of the package with the package treestats (#139) |
