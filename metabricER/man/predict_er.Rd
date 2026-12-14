\name{predict_er}
\alias{predict_er}
\title{Predict ER Status Using the Frozen METABRIC Model}
\usage{predict_er(newdata, type = c("class", "prob", "both"))}
\arguments{
  \item{newdata}{A data.frame containing the fifteen numeric gene columns
    listed by \code{er_gene_schema()}. Rows are samples. Extra columns are
    ignored; required columns are selected by name and reordered internally.}
  \item{type}{Output format. The default \code{"class"} returns classified
    outcomes. \code{"prob"} returns scores for the Positive class.
    \code{"both"} returns classes, scores and imputation counts.}
}
\description{Applies the same frozen coefficients, seven engineered features,
training medians and threshold as the evaluated elastic net model.}
\details{
Input values must use the provided METABRIC mRNA z-score scale. Raw counts, TPM
and protein values are not interchangeable with these inputs. The function
does not standardize a new batch or train a model.

Individual \code{NA} entries are replaced by the corresponding saved training
medians. Missing gene columns, entirely missing samples, duplicate column names,
empty inputs, non-numeric columns, infinite values and \code{NaN} produce an
informative error. A score greater than or equal to 0.545 is classified as
\code{"Positive"}. Input row order is preserved. Probability scores concern
the curated \code{er_status} task and are not separately calibrated by this package.
}
\value{For \code{type = "class"}, a character vector containing
\code{"Negative"} or \code{"Positive"}. For \code{type = "prob"}, a numeric
vector of Positive scores. For \code{type = "both"}, a data.frame with columns
\code{predicted_class}, \code{probability_positive} and \code{n_imputed}.}
\examples{
x <- example_er()
predict_er(x)
predict_er(x, type = "both")
}
\seealso{\code{\link{example_er}}, \code{\link{er_gene_schema}},
\code{\link{er_model_info}}}
