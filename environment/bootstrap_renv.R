# Creates a project-local reproducible R environment and then snapshots it.
# Run deliberately from RStudio/R once; it installs packages and changes only this repository.
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::init(bare = TRUE)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

cran <- c("WGCNA", "dtangle", "matrixStats", "survival", "ggplot2", "jsonlite", "openssl")
renv::install(cran)
BiocManager::install(c("limma", "rhdf5"), ask = FALSE, update = FALSE)
renv::snapshot(prompt = FALSE)
message("Created renv.lock. Review it, then commit it to Git.")
