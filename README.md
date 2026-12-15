# METABRIC Explorer

**[Open the Shiny app](https://mumu123.shinyapps.io/metabric-explorer/)** · **[Download the R package](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0.tar.gz)** · [All downloads](downloads/README.md) · [User guide](docs/USER_GUIDE.md) · [中文指南](docs/QUICKSTART.zh-CN.md)

Explore breast cancer gene expression in 1,904 METABRIC tumours and predict curated oestrogen receptor (ER) status from 15 genes. The Shiny app and the `metabricER` R package use the same fixed elastic net model.

[![METABRIC Explorer 0.2.1 overview with links to the database and ER prediction](docs/images/overview.webp)](https://mumu123.shinyapps.io/metabric-explorer/)

[Release 1.0.0](https://github.com/mumuzishuo/bio215/releases/tag/v1.0.0) · [R manual ZIP](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0_manual.zip) · [Reproducibility checks](docs/VALIDATION.md) · [README.Rmd](README.Rmd)

## Try it in the browser

In the [web app](https://mumu123.shinyapps.io/metabric-explorer/), select **Predict → Upload CSV → Load example → Run batch prediction**. The first five samples should be positive and the last five negative. [Compare the ten scores](downloads/example_predictions.csv).

| What would you like to do? | Where to start |
| --- | --- |
| Find a subgroup and export its records | **Database** lets you filter patients and export 693 clinical, expression and mutation fields. [Browse the source table](data/METABRIC_RNA_Mutation.csv) |
| Compare expression across subtypes | **Visualise → Gene panel** shows expression medians and gene correlations for your selection. [Follow the walkthrough](docs/USER_GUIDE.md) |
| Score a batch in R | [Download the example CSV](https://github.com/mumuzishuo/bio215/raw/main/downloads/example_input.csv) and check the [15 required columns](downloads/input_schema.csv). |
| Run Shiny on your computer | [Download the local app 0.2.1](https://github.com/mumuzishuo/bio215/raw/main/downloads/METABRIC_Explorer_v0.2.1.zip) and follow the [setup instructions](downloads/README.md). |

The public app opens without a GitHub account. Repository downloads require access while this repository is private.

## Install from GitHub

Run this once in R 4.1 or later. The package lives in a subdirectory of the BIO215 repository.


``` r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}
remotes::install_github("mumuzishuo/bio215", subdir = "metabricER", upgrade = "never")
```

## Run a prediction in R

If GitHub installation is unavailable, [download the source archive](downloads/README.md) and install it from the file. Then try the following with either installation.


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
head(predict_er(x, type = "both"), 1)
```

```
##   predicted_class probability_positive n_imputed
## 1        Positive            0.9997056         0
```

The default output is one **class label** per row. The first five examples should return Positive and the last five Negative. Use the supplied METABRIC mRNA z-score scale. Raw counts, TPM and new batch-wise standardisation change the meaning of the inputs.

[CSV workflow](docs/USER_GUIDE.md) · [Function examples](metabricER/README.md) · [Required fields](downloads/input_schema.csv)

## Explore the 15-gene panel

The left heatmap compares median expression across molecular subtypes. The right shows Spearman correlations between genes in the same selection. For example, GATA3 and MAPT have a correlation of **0.615** across the full cohort. Change the filters in **Database** to explore how that association varies.

[![Gene panel in Shiny showing subtype medians and a 15 by 15 correlation matrix](docs/images/gene-panel.webp)](https://mumu123.shinyapps.io/metabric-explorer/)

## How well did the model perform?

The team used 1,523 patients for development and reserved 381 for testing. The model combines 15 gene measurements with seven derived features. It predicts ER-positive when the score is **at least 0.545**, a threshold selected using training predictions.

![Held-out ER scores and confusion matrix. 282 true positives, 10 false negatives, 2 false positives and 87 true negatives.](docs/images/test-results.png)

| AUROC (95% bootstrap CI) | Accuracy | Sensitivity | Specificity |
| --- | --- | --- | --- |
| 0.9942 (0.9868–0.9989) | 369/381 · 96.85% | 282/292 · 96.58% | 87/89 · 97.75% |

[Precision–recall areas](validation/pr_intervals.csv) were **0.9984** for ER-positive and **0.9677** for ER-negative tumours. The respective prevalence baselines were 0.7664 and 0.2336.

Of the 12 errors, ten were ER-positive tumours classified as negative. These results measure agreement with curated ER labels **within METABRIC**. The source expression values were standardised across the cohort. External clinical performance and individual risk calibration remain unverified. For research and teaching only.

[Patient-level predictions](outputs/4_test_eval_and_robustness/tables/test_set_predictions_detailed.csv) · [Model comparison](outputs/4_test_eval_and_robustness/figures/fig3_model_benchmark_evaluation.pdf) · [Gene attribution](outputs/5_model_interpretation/figures/fig5_shap_global_and_concordance.pdf)

## Code and documentation

[Release notes](NEWS.md) · [Windows, Linux and Shiny checks](https://github.com/mumuzishuo/bio215/actions/workflows/verify.yml)

| Module | Source | Documentation |
| --- | --- | --- |
| Machine learning | [20 analysis scripts](scripts/) · [Archived results](outputs/) | [Methods and limitations](docs/MODELLING.md) · [中文建模指南](METABRIC_ER_Model_Build_Guide.md) |
| Shiny 0.2.1 | [Application source](shiny/) | [User guide](docs/USER_GUIDE.md) · [Cloud deployment](docs/SHINY_CLOUD_DEPLOYMENT.md) |
| metabricER 0.1.0 | [R package source](metabricER/) | [Function examples](metabricER/README.md) · [Downloads and checksums](downloads/README.md) |

The [validation guide](docs/VALIDATION.md) explains how to build the package, check the Shiny backend and reproduce the held-out results without training a new model.

## Data and credits

BIO215 Capstone Project · Package maintainer [Shengjie Sun](mailto:sunshengjie383@163.com) · [Report an issue](https://github.com/mumuzishuo/bio215/issues)

Raghad Alharbi, [Breast Cancer Gene Expression Profiles (METABRIC), Zenodo v1](https://doi.org/10.5281/zenodo.4768794), CC BY 4.0. Original studies by [Curtis et al. (2012)](https://doi.org/10.1038/nature10983) and [Pereira et al. (2016)](https://doi.org/10.1038/ncomms11479). The Shiny and R package code carry their own MIT licences. The [cover illustration](shiny/COVER.md) is decorative.
