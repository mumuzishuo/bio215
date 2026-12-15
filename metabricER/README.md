---
title: "metabricER"
output: github_document
---

# metabricER

**Predict oestrogen receptor status from 15 mRNA measurements.** This R package uses the frozen elastic net classifier behind [METABRIC Explorer](https://mumu123.shinyapps.io/metabric-explorer/). No model fitting or network access is required to score samples after installation.

> Use the original METABRIC mRNA z-score scale. The model predicts curated ER status for a breast tumour. It does not estimate a person's risk of developing cancer.

## Install from GitHub

Use R 4.1 or later. The repository contains the Shiny app and analysis as well as the R package, so specify the `metabricER` subdirectory.


``` r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}
remotes::install_github("mumuzishuo/bio215", subdir = "metabricER",
                        upgrade = "never")
```

Alternatively, download [metabricER 0.1.0](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0.tar.gz) and select the intact archive when R prompts you.


``` r
install.packages(file.choose(), repos = NULL, type = "source")
```

## Predict a class


``` r
library(metabricER)
x <- example_er()
predict_er(x)
```

```
##  [1] "Positive" "Positive" "Positive" "Positive" "Positive" "Negative"
##  [7] "Negative" "Negative" "Negative" "Negative"
```

The default result is one class per input row. The ten training examples check the interface. To inspect the ER-positive scores and number of inputs replaced by training medians, request both outputs.


``` r
result <- predict_er(x, type = "both")
result
```

```
##    predicted_class probability_positive n_imputed
## 1         Positive          0.999705598         0
## 2         Positive          0.908643180         0
## 3         Positive          0.863177020         0
## 4         Positive          0.996478861         0
## 5         Positive          0.996793650         0
## 6         Negative          0.008126196         0
## 7         Negative          0.086550223         0
## 8         Negative          0.010097935         0
## 9         Negative          0.352054607         0
## 10        Negative          0.001303639         0
```

``` r
stopifnot(identical(result$predicted_class, predict_er(x)))
```

## Prepare your own data


``` r
er_gene_schema()$feature
```

```
##  [1] "gata3"   "mapt"    "igf1r"   "bcl2"    "cdk6"    "ccne1"   "egfr"   
##  [8] "srd5a1"  "ttyh1"   "hsd17b4" "ar"      "erbb2"   "hsd17b8" "aph1b"  
## [15] "bmpr1b"
```

``` r
er_model_info()$threshold
```

```
## [1] 0.545
```

- Supply one sample per row, with the exact lowercase gene names returned above. Column order can change. Additional columns are ignored.
- Use numeric values. An individual `NA` uses the stored training median. Missing columns, duplicate names and entirely missing samples cause an error.
- `predict_er(x, type = "prob")` returns only the ER-positive scores. The classification rule uses the unrounded score at or above 0.545 for Positive.

## Model performance

The model combines 15 mRNA values and seven derived features. It was developed on 1,523 patients and evaluated against curated labels in 381 held-out METABRIC patients.

| Measure | Held-out estimate |
| --- | --- |
| AUROC (95% bootstrap interval) | 0.9942 (0.9868–0.9989) |
| PR area, ER-positive / ER-negative | 0.9984 / 0.9677 |
| Accuracy | 369/381 (96.85%) |
| Sensitivity | 282/292 (96.58%) |
| Specificity | 87/89 (97.75%) |
| Brier score | 0.0224 |

The test set comes from the same dataset, which was standardised upstream. The model has no independent clinical validation. The scores are uncalibrated for individual clinical decisions.

## Data and support

Raghad Alharbi, [METABRIC on Kaggle](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric), [Zenodo v1](https://doi.org/10.5281/zenodo.4768794), CC BY 4.0. The package includes example and verification data, the frozen model and attribution in `inst/DATA_SOURCE.md`.

[User guide](https://github.com/mumuzishuo/bio215/blob/main/docs/USER_GUIDE.md) · [Downloads](https://github.com/mumuzishuo/bio215/tree/main/downloads) · [Report an issue](https://github.com/mumuzishuo/bio215/issues)

Maintained by [Shengjie Sun](mailto:sunshengjie383@163.com).
