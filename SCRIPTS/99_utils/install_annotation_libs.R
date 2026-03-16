
# Install Annotation Packages locally

HOME_DIR <- Sys.getenv("PROJECT_HOME", unset="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
lib_dir <- file.path(HOME_DIR, "SCRIPTS", "R_libs")
if (!dir.exists(lib_dir)) dir.create(lib_dir)
.libPaths(c(lib_dir, .libPaths()))

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "http://cran.us.r-project.org", lib = lib_dir)

BiocManager::install(c("AnnotationDbi", "org.Dr.eg.db"), lib = lib_dir, update = FALSE, ask=FALSE)

message("Installation complete.")
