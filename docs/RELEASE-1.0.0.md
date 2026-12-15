## METABRIC Explorer

Explore 1,904 METABRIC tumours, compare expression patterns and predict oestrogen receptor status from 15 mRNA measurements. This release integrates **Shiny 0.2.1**, **metabricER 0.1.0** and **model 1.0.0**.

[Launch Shiny](https://mumu123.shinyapps.io/metabric-explorer/) · [User guide](https://github.com/mumuzishuo/bio215/blob/v1.0.0/docs/USER_GUIDE.md) · [中文指南](https://github.com/mumuzishuo/bio215/blob/v1.0.0/docs/QUICKSTART.zh-CN.md)

### Install the pinned release

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("mumuzishuo/bio215", ref = "v1.0.0", subdir = "metabricER", upgrade = "never")
library(metabricER)
predict_er(example_er())
```

### Choose an asset

- **metabricER_0.1.0.tar.gz** is the R source installer. Keep it compressed and select it with `install.packages(file.choose(), repos = NULL, type = "source")`.
- **METABRIC_Explorer_v0.2.1.zip** contains the local website. Extract and select `setup.R` with `source(file.choose())`. First launch may require internet access to install dependencies.
- **metabricER_0.1.0_manual.zip** contains the offline pkgdown reference and tutorials. Extract and open `index.html`.
- **example_input.csv**, **example_predictions.csv** and **input_schema.csv** give ten example rows, their expected results and input specifications. Verify the six files against **SHA256SUMS**.

The frozen classifier reproduced all 381 archived test calls. It agreed with 369 of the 381 observed curated labels, with AUROC 0.9942. These are within-dataset results for research and teaching. Use the supplied METABRIC expression scale.

[Data credit and licence](https://doi.org/10.5281/zenodo.4768794) · [Verification details](https://github.com/mumuzishuo/bio215/blob/v1.0.0/docs/VALIDATION.md)
