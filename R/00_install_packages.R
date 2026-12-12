packages <- c(
  "data.table", "terra", "ncdf4", "jsonlite", "curl",
  "Kendall", "ggplot2", "geodata", "lubridate"
)

missing_packages <- packages[
  !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}