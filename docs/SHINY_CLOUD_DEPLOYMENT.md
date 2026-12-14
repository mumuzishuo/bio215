# METABRIC Explorer cloud deployment

The local app remains in `shiny/`. Its installed metabricER dependency is suitable for local use. A package installed from a local tarball cannot be restored by shinyapps.io from its package metadata. Build the cloud directory before publishing.

```bash
python scripts/6_deployment/24_prepare_cloud_app.py . /path/to/new/METABRIC_Explorer_cloud_v0.2.1
```

The builder copies the canonical website and the package's frozen model and scoring source. It adapts only the model resource lookup to use the bundled directory. Website calls to the prediction API use an isolated R environment. Numerical prediction, validation, imputation and the 0.545 threshold are unchanged. The original scoring source and SHA-256 hashes are included in `model/`. This directory uses CRAN dependencies and requires no GitHub credentials on the server.

Connect the publishing account locally with `rsconnect::setAccountInfo()`. Keep tokens and secrets outside the project. Never include that command in screenshots or source control. The supplied script targets `mumu123` on shinyapps.io and uses the application name `metabric-explorer`. An existing application of the same name in this account will be updated.

In RStudio run the following and choose `deploy.R` inside the generated directory.

```r
source(file.choose())
```

This publishes the website and the public METABRIC source table. An explicit file list excludes the deployment script, local R histories, deployment records and other unrelated files. The website is intended for public research and teaching access. The separate m6A application uses a different application name.

Expected URL after successful deployment is `https://mumu123.shinyapps.io/metabric-explorer/`. This is a proposed URL until the server confirms deployment. Linux local checks and prediction parity do not establish cloud deployment success. Inspect deployment output and open the final URL to confirm startup, charts and example prediction.

If dependency resolution reports a package with an unknown source, retain that error and the package name. If building succeeds but startup fails, inspect `rsconnect::showLogs(appName = "metabric-explorer", account = "mumu123", server = "shinyapps.io")`.

See [rsconnect package dependency documentation](https://rstudio.github.io/rsconnect/reference/appDependencies.html) and [deployApp documentation](https://rstudio.github.io/rsconnect/reference/deployApp.html).
