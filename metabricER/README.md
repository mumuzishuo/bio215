---
title: "metabricER"
---



`metabricER` predicts curated ER status from fifteen METABRIC mRNA z-score
columns, using the frozen elastic net model evaluated in the BIO215 project.
[METABRIC Explorer](https://mumu123.shinyapps.io/metabric-explorer/) uses the same scoring logic.

Version 0.1.0 has been installed and tested locally. `R CMD check --no-manual`
completed with **0 errors, 0 warnings and 0 notes** on R 4.5.0 / Debian 13.
Maintainer: Shengjie Sun <sunshengjie383@163.com>.

## Install from a file

Download [metabricER 0.1.0](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0.tar.gz) and keep the archive intact. In R 4.1 or later, run this command and select the downloaded file.

```r
install.packages(file.choose(), repos = NULL, type = "source")
```

## Install from GitHub

Alternatively, with access to the development branch, run the following in R.


``` r
install.packages("remotes")
remotes::install_github("mumuzishuo/bio215",
  ref = "codex/deployment-handoff-v1", subdir = "metabricER", upgrade = "never")
```

After the reviewed package is merged, omit `ref` to install the default branch.
The GitHub installation command still needs verification from a user session
with repository access; local source installation has passed.


``` r
library(metabricER)
x <- example_er()
predict_er(x)
```

```
##  [1] "Positive" "Positive" "Positive" "Positive" "Positive" "Negative"
##  [7] "Negative" "Negative" "Negative" "Negative"
```

``` r
predict_er(x, type = "both")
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

The default output is a vector of **classes**. `type = "prob"` returns ER-positive
scores. Input row order is preserved, extra columns are ignored, and required
gene columns are reordered internally. Individual NA values use saved training
medians; missing gene columns and completely missing samples produce clear errors.


``` r
er_gene_schema()
```

```
##    feature    type                 units missing_value_replacement train_min
## 1    gata3 numeric provided mRNA z-score                    0.2725   -2.8126
## 2     mapt numeric provided mRNA z-score                    0.2023   -1.9292
## 3    igf1r numeric provided mRNA z-score                    0.0785   -2.3856
## 4     bcl2 numeric provided mRNA z-score                    0.1136   -2.7919
## 5     cdk6 numeric provided mRNA z-score                   -0.1837   -2.2784
## 6    ccne1 numeric provided mRNA z-score                   -0.2826   -1.5259
## 7     egfr numeric provided mRNA z-score                   -0.2978   -1.2194
## 8   srd5a1 numeric provided mRNA z-score                   -0.2543   -2.1208
## 9    ttyh1 numeric provided mRNA z-score                   -0.3326   -0.9160
## 10 hsd17b4 numeric provided mRNA z-score                    0.0191   -3.9937
## 11      ar numeric provided mRNA z-score                    0.1094   -2.2995
## 12   erbb2 numeric provided mRNA z-score                   -0.1715   -3.2369
## 13 hsd17b8 numeric provided mRNA z-score                    0.0457   -3.2053
## 14   aph1b numeric provided mRNA z-score                    0.0138   -2.9178
## 15  bmpr1b numeric provided mRNA z-score                   -0.5105   -1.1697
##    train_max
## 1     2.2028
## 2     2.3416
## 3     4.8668
## 4     2.6561
## 5     7.3807
## 6     5.6441
## 7     9.5426
## 8     6.5349
## 9     6.4123
## 10    4.2983
## 11    4.2629
## 12    2.8582
## 13    3.5314
## 14    3.8819
## 15    2.6559
```

``` r
er_model_info()
```

```
## $model_id
## [1] "metabric-er-enet-1.0.0"
## 
## $model_version
## [1] "1.0.0"
## 
## $algorithm
## [1] "Elastic Net logistic regression; frozen script-12 coefficients"
## 
## $target
## [1] "er_status"
## 
## $genes
##  [1] "gata3"   "mapt"    "igf1r"   "bcl2"    "cdk6"    "ccne1"   "egfr"   
##  [8] "srd5a1"  "ttyh1"   "hsd17b4" "ar"      "erbb2"   "hsd17b8" "aph1b"  
## [15] "bmpr1b" 
## 
## $n_model_features
## [1] 22
## 
## $threshold
## [1] 0.545
## 
## $threshold_operator
## [1] ">="
## 
## $positive_class
## [1] "Positive"
## 
## $negative_class
## [1] "Negative"
## 
## $input_scale
## [1] "Provided METABRIC cohort-level mRNA z-scores; no new scaling"
## 
## $source_model_md5
## [1] "88bfed0c97438e46302018ef7dfdd145"
```

Inputs must have the same provided mRNA z-score scale as the training data.
Do not supply raw counts or TPM and do not standardize each uploaded batch.

| Held-out evaluation | Value |
| --- | ---: |
| Test patients | 381 |
| AUROC | 0.99419 |
| Accuracy at threshold 0.545 | 96.85% |
| Brier score | 0.02241 |
| TP / FN / TN / FP | 282 / 10 / 87 / 2 |

These describe the within-dataset held-out task. IHC concordance is a separate
comparison in the same patients, and the probability scores are not separately
calibrated by this package. The exported model reproduces all 381 stored
predictions to floating-point precision.

Data: [Kaggle METABRIC](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric).
The exact source file matches [Raghad Alharbi's Zenodo v1](https://doi.org/10.5281/zenodo.4768794),
MD5 `c619471beb87af0f9fd4e4a40058654d`. The package contains only training
examples, a frozen prediction bundle and a prediction fixture. It does not train
or select a model on these fixtures. See `inst/DATA_SOURCE.md` for attribution.

[User guide](https://github.com/mumuzishuo/bio215/blob/main/docs/USER_GUIDE.md) · [Downloads](https://github.com/mumuzishuo/bio215/tree/main/downloads)
Report issues at <https://github.com/mumuzishuo/bio215/issues>.
