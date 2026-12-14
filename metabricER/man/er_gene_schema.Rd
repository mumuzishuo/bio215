\name{er_gene_schema}
\alias{er_gene_schema}
\title{Read the Model Input Schema}
\usage{er_gene_schema()}
\description{Lists required gene columns, numeric types, units, saved training
medians and observed training ranges. Training minima and maxima are descriptive
references and do not establish a validated range for new populations.}
\value{A data.frame with columns \code{feature}, \code{type}, \code{units},
\code{missing_value_replacement}, \code{train_min}, and \code{train_max}.}
\examples{er_gene_schema()}
