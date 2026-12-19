# Installs the R packages used by the SglyLUAD scripts (R 4.6.0 was used; versions in README.md).
cran <- c("lme4", "Matrix", "survival", "readxl", "openxlsx", "writexl", "ggplot2", "patchwork", "ggrepel", "scales",
          "ragg", "systemfonts", "ggtext", "pdftools", "BiocManager")
miss <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")
