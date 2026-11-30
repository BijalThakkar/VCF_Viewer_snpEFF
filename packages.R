# packages.R

packages <- c(
  "shiny", "DT", "plotly", "vcfR", "dplyr", "gtools",
  "ggplot2", "circlize", "shinycssloaders", "shinythemes",
  "ggbreak", "UpSetR", "data.table"
)

# Install any missing packages
installed <- rownames(installed.packages())
for (pkg in packages) {
  if (!pkg %in% installed) {
    install.packages(pkg, dependencies = TRUE)
  }
}

# Load all packages
invisible(lapply(packages, library, character.only = TRUE))
