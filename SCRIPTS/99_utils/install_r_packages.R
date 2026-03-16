# Configure Local Library
lib_dir <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(lib_dir)) dir.create(lib_dir, recursive = TRUE)
.libPaths(c(lib_dir, .libPaths()))

cat("Installing to:", lib_dir, "\n")

# Install missing packages
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager", lib=lib_dir, repos = "http://cran.us.r-project.org")

# CRAN packages
install.packages(c("dplyr", "ggplot2"), lib=lib_dir, repos = "http://cran.us.r-project.org")

# Bioconductor packages
BiocManager::install(c("limma", "msigdbr", "fgsea"), lib=lib_dir, update=FALSE, ask=FALSE)
