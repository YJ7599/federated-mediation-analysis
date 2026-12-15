## Installs the R packages the code needs (R >= 4.1).
pkgs <- c("MASS", "dplyr", "ggplot2")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  lib <- Sys.getenv("R_LIBS_USER")
  if (!nzchar(lib)) lib <- .libPaths()[1]
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
}
cat("Packages ready:", paste(pkgs, collapse = ", "), "\n")
