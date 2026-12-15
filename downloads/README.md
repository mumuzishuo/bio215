# Downloads

[Project home](../README.md) · [Use Shiny online](https://mumu123.shinyapps.io/metabric-explorer/) · [User guide](../docs/USER_GUIDE.md) · [中文指南](../docs/QUICKSTART.zh-CN.md)

The hosted app needs no installation. To work locally, choose one of the first two downloads. If a download opens a preview, use **Download raw file** on the GitHub file page. Sign in with repository access for private files.

| Download | Contents | File page |
| --- | --- | --- |
| [metabricER 0.1.0 · TAR.GZ](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0.tar.gz) | R source package with model 1.0.0, help and examples | [Package](metabricER_0.1.0.tar.gz) |
| [METABRIC Explorer 0.2.1 · ZIP](https://github.com/mumuzishuo/bio215/raw/main/downloads/METABRIC_Explorer_v0.2.1.zip) | Local Shiny app, full dataset and bundled R package installer | [App](METABRIC_Explorer_v0.2.1.zip) |
| [R documentation · ZIP](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0_manual.zip) | Extract and open `index.html` for the function reference, CSV tutorial and validation walkthrough | [Manual](metabricER_0.1.0_manual.zip) |
| [Example input · CSV](https://github.com/mumuzishuo/bio215/raw/main/downloads/example_input.csv) | Ten example rows with the 15 required headers | [Input](example_input.csv) |
| [Expected output · CSV](https://github.com/mumuzishuo/bio215/raw/main/downloads/example_predictions.csv) | Class, ER-positive score and count of imputed values in input order | [Output](example_predictions.csv) |
| [Input schema · CSV](https://github.com/mumuzishuo/bio215/raw/main/downloads/input_schema.csv) | Names, units, training medians and observed ranges | [Schema](input_schema.csv) |

## Install only the R package

Use R 4.1 or later. Leave the `.tar.gz` compressed and select it when prompted.

```r
install.packages(file.choose(), repos = NULL, type = "source")
library(metabricER)
packageVersion("metabricER")
table(predict_er(example_er()))
```

Expect version `0.1.0` and five predictions of each class. The package uses base R and the standard `stats` and `utils` packages. No GitHub token is needed after downloading.

## Start the local website

1. **Extract the ZIP** into a new folder. Keep `data/`, `installer/`, `R/` and `www/` together.
2. In a fresh RStudio session, run the line below and select `METABRIC_Explorer_v0.2.1/setup.R`.

```r
source(file.choose())
```

Setup uses the included package if needed and downloads missing or outdated Shiny dependencies from CRAN. Allow internet access on first launch. The browser opens a local address. Keep R running and use **Stop** in RStudio to end the session. No shinyapps.io account is required.

## Verify a download

[SHA-256 checksums](SHA256SUMS) cover the six files above. For example, in Windows PowerShell, run this from your download folder and compare the hash with the matching line.

```powershell
Get-FileHash .\metabricER_0.1.0.tar.gz -Algorithm SHA256
```

The ZIP includes the same `metabricER_0.1.0.tar.gz` offered separately. Data credit goes to [Raghad Alharbi, Zenodo v1](https://doi.org/10.5281/zenodo.4768794), CC BY 4.0.
