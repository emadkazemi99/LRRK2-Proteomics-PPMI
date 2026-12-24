# Install required R packages explicitly in an appropriate R environment.
# The historical manuscript used R 4.4.1 (Bioconductor 3.20).
# Consult docs/SOFTWARE_VERSIONS.md for available version information.
cran <- c("arrow", "data.table", "dplyr", "readxl", "DBI", "duckdb",
          "statmod", "msigdbr", "digest", "lme4", "lmerTest", "emmeans",
          "lmtest", "sandwich", "ggplot2", "ggrepel", "patchwork", "ragg",
          "scales", "stringr", "tibble", "BiocManager")
bioc <- c("limma", "fgsea", "AnnotationDbi", "org.Hs.eg.db")
missing_cran <- setdiff(cran, rownames(installed.packages()))
if (length(missing_cran)) install.packages(missing_cran, repos="https://cloud.r-project.org")
missing_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask=FALSE, update=FALSE)
