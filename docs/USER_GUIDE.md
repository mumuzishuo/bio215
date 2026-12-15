# Using METABRIC Explorer

[Project home](../README.md) · [Launch Shiny](https://mumu123.shinyapps.io/metabric-explorer/) · [Download files](../downloads/README.md) · [中文指南](QUICKSTART.zh-CN.md)

[Download the offline R manual](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0_manual.zip) and open `index.html` after extraction. For installation from GitHub, see [the project README](../README.md#install-from-github).

## Explore a cohort

1. Start in **Overview**. The original table contains 1,904 tumours, including 1,459 ER-positive and 445 ER-negative records. The overview always uses the full table.
2. In **Database**, clear **Positive** and keep **Negative** selected. With other filters at their defaults, there should be 445 records. Search **Field guide** to check field definitions, missingness and which genes the model uses.
3. Open **Visualise**. Check that the count still reads 445. **Edit filters** returns to Database. Restore both ER groups before comparing them.
4. To export, choose the filtered cohort or the full table in **Database**. Both CSVs include all 693 fields. Choosing up to 30 display columns only changes the table view.

## Read the plots

| View | Try this | What to read |
| --- | --- | --- |
| Distributions | Select GATA3 and compare ER groups | Violin width reflects density. The box shows the median and middle half of the observations. |
| Scatter / Density | Compare GATA3 with MAPT | The scatterplot colours points by group. Density counts the selected patients in each two-dimensional bin. Full-cohort Spearman correlation is about 0.615. |
| Gene panel | Group by molecular subtype | Left cells show group medians. Right cells show gene correlations across the selection. Export both matrices as one long CSV. |
| Mutations | Compare the most frequently annotated genes | Each ER group uses its own denominator. Frequency means the fraction with a nonzero mutation annotation. |

![Median expression by subtype and pairwise Spearman correlation across selected tumours](images/gene-panel.webp)

A blank correlation can indicate a constant gene or insufficient data. Select at least three patients and check missingness. Use the download icon on supported plots for PNG export.

## Predict from examples or CSV

In **Predict → Upload CSV**, click **Load example** and **Run batch prediction**. The [ten example rows](../downloads/example_input.csv) come from the training data and check installation only. Compare [reference scores](../downloads/example_predictions.csv) in the same order, allowing for display rounding. Row 1 scores about 0.999706 and row 6 about 0.008126. All ten have zero imputed values.

For a single sample, open **Manual entry**, load an example and run the prediction. Changing a value clears the old result. For a batch, upload a comma-separated file up to 20 MB and 10,000 rows. Inspect the preview, run the prediction and export the results. Use only public or authorised de-identified inputs. Keep confidential records off the public service.

### Input contract

Use one row per sample. Copy these exact lowercase column names from the [schema](../downloads/input_schema.csv). Order can vary.

```text
gata3,mapt,igf1r,bcl2,cdk6,ccne1,egfr,srd5a1,ttyh1,hsd17b4,ar,erbb2,hsd17b8,aph1b,bmpr1b
```

- Use numeric values on the supplied METABRIC mRNA z-score scale. Raw counts, TPM and within-upload z-scores are incompatible. Training ranges help check scale and are not clinical limits.
- Each gene column must appear once. A numeric `NA` uses the stored training median. A row missing all 15 values, duplicate headers, text in gene columns, `Inf` or `NaN` will fail validation.
- Shiny can retain `sample_id` or `patient_id`. Other columns do not contribute to the score. The R prediction function returns results in input order.

## Repeat the batch in R

Follow the [installation instructions](../downloads/README.md). Run this example with the downloaded `example_input.csv` and choose a writable working directory for the output.

```r
library(metabricER)
x <- read.csv(file.choose(), check.names = FALSE)
stopifnot(all(er_gene_schema()$feature %in% names(x)))
out <- predict_er(x, type = "both")
ids <- intersect(c("sample_id", "patient_id"), names(x))
if (length(ids)) out <- cbind(x[ids], out)
write.csv(out, "metabric_predictions.csv", row.names = FALSE)
table(out$predicted_class)
```

`predict_er(x)` returns class labels. Use `type = "prob"` for scores alone or `type = "both"` for the three columns below. Inspect `er_model_info()` for the model version and `?predict_er` for help.

| Field | Interpretation |
| --- | --- |
| `predicted_class` | Positive for a score ≥ 0.545, otherwise Negative |
| `probability_positive` | Model score for curated ER-positive status. Individual risk calibration has not been established. |
| `n_imputed` | Number of missing gene values replaced using training medians |

## Check model performance

**Model** shows 381 held-out cases. The score distribution uses the known curated labels. In **Predict**, colours indicate predicted labels. The difference matters when reviewing errors. The importance chart measures the effect of shuffling each gene, with error bars showing one standard deviation over 100 permutations. This describes model reliance and cannot establish a biological mechanism.

Read the [methods and evaluation limits](MODELLING.md) before citing results. The tool supports research and teaching. It has no established clinical diagnostic use.

## Troubleshooting

| Symptom | Next step |
| --- | --- |
| GitHub returns 404 or a sign-in page | Check repository access. Use the public app or obtain the archive from a project member. |
| R cannot find `metabricER` | Install the intact `.tar.gz` in the active R session. Check `packageVersion("metabricER")`. |
| Setup reports a loaded dependency | Restart R, run `source(file.choose())` again and select the extracted `setup.R`. |
| Missing genes or invalid values | Compare headers with the schema, check the CSV separator and remove unit labels from numeric cells. |
| Empty plots | Reset the database filters, check the selected sample count and try another variable. |
