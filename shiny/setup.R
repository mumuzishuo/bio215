# Local setup and launch. In RStudio run source(file.choose()) and choose this file.
setup_path <- tryCatch(sys.frame(1L)$ofile, error = function(e) NULL)
if (is.null(setup_path)) {
  stop("In RStudio run source(file.choose()) and choose setup.R in the extracted app folder.")
}
setup_dir <- dirname(normalizePath(setup_path, winslash = "/", mustWork = TRUE))
needed <- c("shiny", "bslib", "DT", "plotly")
minimum <- c(shiny = "1.8.0", bslib = "0.7.0", DT = "0.33", plotly = "4.10.0")
missing <- needed[!vapply(needed, function(p) {
  tryCatch(utils::packageVersion(p) >= minimum[p], error = function(e) FALSE)
}, logical(1))]
in_use <- intersect(missing, loadedNamespaces())
if (length(in_use)) stop("Restart R with Session > Restart R, then run setup.R again to update: ",
                         paste(in_use, collapse = ", "))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
if (any(!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)))) {
  stop("Some dependencies were not installed. Check the installation messages above, then run setup.R again.")
}
if (!requireNamespace("metabricER", quietly = TRUE)) {
  archive <- file.path(setup_dir, "installer", "metabricER_0.1.0.tar.gz")
  if (!file.exists(archive)) stop("Install the supplied metabricER source package before launching.")
  install.packages(archive, repos = NULL, type = "source")
}
cat("Opening METABRIC Explorer. Click Stop in RStudio to stop the local server.\n")
shiny::runApp(setup_dir, launch.browser = TRUE)
