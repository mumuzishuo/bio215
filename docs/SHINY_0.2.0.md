# METABRIC Explorer 0.2.0

The new home page brings cohort counts, receptor composition and molecular profiles into a single view. The embedded [cover illustration](../shiny/COVER.md) is labelled on screen. It is separate from every data source used for the plots.

## Reading the charts

- Overview always includes all 1,904 patients. The receptor selector changes the ring chart. The adjacent stacked bars always group ER status and can display counts or within-group percentages.
- Visualise uses the Database selection. The scatter plot preserves group colours. The density view pools observations into two-dimensional bins, and the correlation uses finite paired values. Each patient contributes at most once to a gene's mutation frequency. An absent ER group has an undefined frequency.
- The median-expression map and Spearman correlation map both use the same 15 measured genes. They describe the selected cohort. The 22 fitted model features include seven engineered terms.
- Model uses the archived [permutation table](../outputs/5_model_interpretation/tables/table_permutation_importance_raw15.csv). Its two rankings are based on the increase in log loss and decrease in AUROC over 100 shuffles per gene. The error bars represent one standard deviation across shuffles.
- Predict scores samples with metabricER 0.1.0 and the locked 0.545 cutoff. The score histogram uses predicted classes. The separate test histogram on Model uses observed ER labels.

## Verification

The [R tests](../shiny/tests/test_app.R) check the cohort totals, full and filtered downloads, selected-group medians, correlations, mutation denominators, empty groups, validation errors and predictions. Run `source("shiny/tests/test_app.R")` from the repository root with dependencies installed.

The [run record](../validation/shiny_0.2.0.json) includes 24 checks in Chromium at desktop and simulated phone widths and a second launch from the extracted ZIP. The reference case covers 381 rows and matches the R package in both classes and probabilities. The example template produces five positives and five negatives. These compare software paths using the same model and reference data.

Testing used the local Linux R 4.5.0 runtime and package versions documented in the [earlier validation](SHINY_LOCAL_VALIDATION_20261214.md). The browser test uses a simulated phone viewport. Windows verification of this update and shinyapps.io publication are pending.

