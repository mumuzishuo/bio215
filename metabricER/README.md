# metabricER


`metabricER` predicts curated ER status from fifteen METABRIC mRNA z-score
columns, using the frozen elastic net model evaluated in the BIO215 project.
The same prediction function is intended for the Shiny app.

Development status: scoring and input-validation tests have passed in R.
Maintainer metadata, package installation and R CMD check are pending; the
installation commands below apply after DESCRIPTION is completed.

Install from the development branch (repository access is required while private):

```r
install.packages("remotes")
remotes::install_github("mumuzishuo/bio215",
  ref = "codex/deployment-handoff-v1", subdir = "metabricER", upgrade = "never")
```

After the reviewed package is merged, omit `ref` to install the default branch.

```r
x <- example_er()
predict_er(x)
predict_er(x, type = "both")
```

The default output is a vector of **classes**. `type = "prob"` returns ER-positive
scores. Input row order is preserved, extra columns are ignored, and required
gene columns are reordered internally. Individual NA values use saved training
medians; missing gene columns and completely missing samples produce clear errors.

```r
er_gene_schema()
er_model_info()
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

The Shiny deployment URL will be added after the app is deployed and tested.
Report issues at <https://github.com/mumuzishuo/bio215/issues>.
