\name{example_er}
\alias{example_er}
\title{Read Example Inputs from the Original Training Split}
\usage{example_er()}
\description{Loads ten examples on the exact input scale used during model
fitting. Only the fifteen required gene columns are included, without patient
identifiers or clinical metadata.}
\value{A data.frame with ten rows and fifteen numeric gene columns.}
\source{Raghad Alharbi, Breast Cancer Gene Expression Profiles (METABRIC),
\url{https://doi.org/10.5281/zenodo.4768794}. See the package data-source notice.}
\examples{str(example_er())}
