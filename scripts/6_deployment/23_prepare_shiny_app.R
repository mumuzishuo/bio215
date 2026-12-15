# Prepare a self-contained local app directory from the canonical repository data.
# Source this script, then call prepare_shiny_app(".", "path/to/METABRIC_Explorer").
prepare_shiny_app <- function(project_dir = ".", destination, package_archive = NULL) {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  if (missing(destination)) stop("Choose a new destination directory.")
  if (file.exists(destination) || dir.exists(destination)) stop("Destination already exists; choose a new directory.")
  app_source <- file.path(project_dir, "shiny")
  raw <- file.path(project_dir, "data", "METABRIC_RNA_Mutation.csv")
  stopifnot(file.exists(file.path(app_source, "app.R")), file.exists(raw),
            unname(tools::md5sum(raw)) == "c619471beb87af0f9fd4e4a40058654d")
  dir.create(destination, recursive = TRUE)
  relative <- c("app.R", "setup.R", "README.md", "COVER.md", "LICENSE", "R", "www", "data")
  for (entry in relative) {
    if (!file.copy(file.path(app_source, entry), destination, recursive = TRUE)) {
      stop("Could not copy app resource: ", entry)
    }
  }
  stopifnot(file.copy(raw, file.path(destination, "data", basename(raw))))
  if (!is.null(package_archive)) {
    stopifnot(file.exists(package_archive))
    installer <- file.path(destination, "installer")
    dir.create(installer)
    stopifnot(file.copy(package_archive, file.path(installer, "metabricER_0.1.0.tar.gz")))
  }
  cat("Prepared app directory:", normalizePath(destination, winslash = "/"), "\n")
  invisible(destination)
}
