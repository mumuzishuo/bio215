# Data and model provenance

The example input and reference fixture are subsets of the source
`data/METABRIC_RNA_Mutation.csv` used for this project. The exact uploaded
file is 8,389,726 bytes with MD5 `c619471beb87af0f9fd4e4a40058654d`, matching
Raghad Alharbi's Zenodo v1 record:
https://doi.org/10.5281/zenodo.4768794

That record specifies Creative Commons Attribution 4.0 International:
https://creativecommons.org/licenses/by/4.0/

The dataset is also distributed at:
https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric

The example input selects the first five ER-positive and first five ER-negative
rows of the original training split, retaining the 15 input genes. The fixture selects 381 held-out rows and the saved
model outcomes. Patient identifiers and clinical metadata are omitted from
these package files. They retain the source-data attribution and terms.

The bundle is a compact representation of the team's evaluated model in
`12_final_models_eval.rds` (MD5 `88bfed0c97438e46302018ef7dfdd145`). It stores
the evaluated intercept, coefficients, feature engineering and training medians.
It is not a newly fitted or selected model. Package source-code licensing does
not replace the source-data terms above.
