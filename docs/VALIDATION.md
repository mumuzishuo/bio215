# Reproduce the software checks

[Home](../README.md) · [Installation](../downloads/README.md) · [Methods](MODELLING.md) · [Release notes](../NEWS.md)

## What was checked for 1.0.0

| Question | Evidence |
| --- | --- |
| Can the package be built, installed and tested? | [R CMD check](../validation/release-check.txt) on Debian with R 4.5.0. The four exported functions have working examples. |
| Does a class prediction reproduce the frozen model? | [Package tests](../metabricER/tests/prediction.R) verify class and score parity for 381 cases, input validation, column order, imputation and batch invariance. |
| Are the inputs traceable? | [Source checks](../validation/release-source.txt) compare 1,523 development and 381 test rows against the saved matrices, with zero patient overlap. |
| Does the public example agree with the software? | [Integration check](../scripts/7_validation/check_release.R) joins archived test IDs to the source data, compares all classes and scores, and checks the 10 training examples separately. |
| Does the Shiny backend handle changes? | [Local test log](../validation/release-shiny.txt) covers filtering, data export, missing values, invalid uploads, prediction and stale-result clearance. [Earlier browser checks](SHINY_LOCAL_VALIDATION_20261214.md) are local checks. |
| Are the reported PR intervals consistent? | [Revised intervals](../validation/pr_intervals.csv) cover both classes for nine distinct score vectors. Their point estimates match the original model archive to within 1e-12. |
| Can the manual be opened offline? | The 12 generated HTML pages were checked at 390 and 1,440 pixels for local links, image loading and horizontal page overflow. |

### Windows and Linux

The [integration run](https://github.com/mumuzishuo/bio215/actions/runs/49488897102) on revision `7f1a5bb` passed on Windows and Ubuntu with R 4.6.2. Both installed the archived file and then reinstalled the GitHub subdirectory at the tested revision. Both reproduced all 381 calls. The website job passed the Shiny tests and built the manual. These checks used authorised repository access. They do not establish anonymous access.

## Install from GitHub

In a fresh R session, install the release or the current default branch. Private repository access requires a GitHub account with permission and credentials configured locally. Never store a token in a script, a screenshot or a commit.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("mumuzishuo/bio215", subdir = "metabricER", upgrade = "never")
library(metabricER)
stopifnot(identical(predict_er(example_er()), rep(c("Positive","Negative"), each = 5)))
```

For the release snapshot add `ref = "v1.0.0"` to the install call. Check the returned installation message before loading the package. If the GitHub download fails, use the [source archive](../downloads/README.md).

## Verify a checkout

Use a clean checkout. From its root run these commands in a terminal with R on the path. The Shiny tests need `shiny`, `bslib`, `DT` and `plotly`. The package itself uses only standard R packages.

```sh
R CMD build --no-manual metabricER
R CMD check --no-manual metabricER_0.1.0.tar.gz
R CMD INSTALL metabricER_0.1.0.tar.gz
Rscript scripts/0_utils/run_all.R --check
Rscript scripts/6_deployment/22_verify_uploaded_assets.R
Rscript scripts/7_validation/check_release.R
Rscript shiny/tests/test_app.R
```

In Linux, run `(cd downloads && sha256sum -c SHA256SUMS)` to verify the archived installers, manual and CSVs. The checked-in installer predates the new documentation. Its prediction code and frozen bundle match the source tree. A new build can differ in documentation and package metadata.

## Rebuild the documentation

From the root, with the package installed, run the following in R. Install `knitr`, `rmarkdown` and `pkgdown` and make Pandoc available first. The first build needs internet access to obtain web dependencies.

```r
knitr::knit("README.Rmd", "README.md")
setwd("metabricER")
knitr::knit("README.Rmd", "README.md")
pkgdown::build_site(install = FALSE, new_process = FALSE, preview = FALSE)
```

Open `metabricER/docs/index.html` from the checkout. The static manual has its own ZIP download and does not depend on a Pages deployment.

### Training script portability

The master preflight and scripts 01–04 ran in a separate checkout path containing spaces, with the working directory outside that checkout. The independent run recovered the same 1,523 development indices, 381 test indices and all archived cross-validation folds. Standalone data auditing records missing downstream packages without inventing version information. Full training still requires the dependencies listed in the version table.

## Statistical verification

Run `Rscript scripts/7_validation/recompute_pr_intervals.R` from the root with `precrec` 0.14.4. It reads the frozen stage-4 predictions. Both the original scores and 2,000 class-stratified bootstrap replicates per model use `precrec::evalmod` with the same interpolation and tie handling. The seed is 2026. The lower and upper endpoints are the 2.5th and 97.5th percentiles. Three elastic-net cutoffs share the same underlying score vector.

Use [the revised CSV](../validation/pr_intervals.csv) for PR intervals in the report. The archived stage-4 table and original RDS retain historical intervals based on trapezoidal integration. The classifier, AUROC, test calls and PR point estimates are unchanged. The complete training pipeline was not retrained for this release.
