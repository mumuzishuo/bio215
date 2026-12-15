# Run from the checkout root with the package installed.
library(metabricER)
stopifnot(as.character(packageVersion("metabricER")) == "0.1.0")
meta <- er_model_info()
stopifnot(meta$model_id == "metabric-er-enet-1.0.0", meta$threshold == 0.545,
          meta$threshold_operator == ">=", length(meta$genes) == 15L)
read_table <- function(path) read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
x <- read_table("downloads/example_input.csv")
y <- read_table("downloads/example_predictions.csv")
stopifnot(identical(x, example_er()), identical(er_gene_schema(), read_table("downloads/input_schema.csv")),
          isTRUE(all.equal(predict_er(x, "both"), y, tolerance = 1e-12)),
          identical(predict_er(x), rep(c("Positive","Negative"), each = 5)))
d <- read_table("data/METABRIC_RNA_Mutation.csv")
ref <- read_table("outputs/4_test_eval_and_robustness/tables/test_set_predictions_detailed.csv")
app <- read_table("shiny/data/test_predictions.csv")
stopifnot(nrow(d) == 1904L, ncol(d) == 693L, nrow(ref) == 381L,
          !anyDuplicated(d$patient_id), !anyDuplicated(ref$patient_id),
          identical(ref[names(app)], app))
idx <- match(ref$patient_id, d$patient_id)
stopifnot(!anyNA(idx), identical(d$er_status[idx], ref$er_status))
profiles <- d[idx, meta$genes, drop = FALSE]
res <- predict_er(profiles, "both")
err <- max(abs(res$probability_positive - ref$prob_pos))
positive <- ref$er_status == "Positive"
call <- res$predicted_class == "Positive"
auc <- mean(outer(res$probability_positive[positive], res$probability_positive[!positive],
                  function(a, b) (a > b) + 0.5 * (a == b)))
stopifnot(identical(res$predicted_class, ref$pred_oof), err < 1e-12,
          sum(call & positive) == 282L, sum(call & !positive) == 2L,
          sum(!call & positive) == 10L, sum(!call & !positive) == 87L,
          abs(auc - 0.994189625981221) < 1e-12)
cat(sprintf("PASS 1904 x 693, 10 examples, 381 test calls, max score difference %.3g, AUROC %.8f\n", err, auc))
