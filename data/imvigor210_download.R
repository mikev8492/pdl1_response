# ================================================================================================
# Export the IMvigor210 dataset to CSV files for downstream Python analysis.
#
# Normally run by download_data.py from the repository root:
#   Rscript data/imvigor210_download.R data
# The optional argument is the output directory (default: "data").
#
# Outputs:
#   <output_dir>/imvigor210_counts.csv    genes (Entrez IDs) x samples, raw read counts
#   <output_dir>/imvigor210_clinical.csv  samples x clinical variables, including response
# ================================================================================================

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# A CRAN mirror must be set for non-interactive installs.
options(repos = c(CRAN = "https://cloud.r-project.org"))

#=======================
# Install dependencies (only those not already installed)
#=======================
is_missing <- function(pkgs) pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

cran_missing <- is_missing(c("BiocManager", "remotes"))
if (length(cran_missing) > 0) install.packages(cran_missing)

bioc_missing <- is_missing(c(
  "Biobase", "DESeq2", "SummarizedExperiment",
  "S4Vectors", "biomaRt", "edgeR", "limma"
))
if (length(bioc_missing) > 0) BiocManager::install(bioc_missing, update = FALSE, ask = FALSE)

# Maintained fork of the IMvigor210CoreBiologies package
if (!requireNamespace("IMvigor210CoreBiologies", quietly = TRUE)) {
  remotes::install_github(
    "BioInfoCloud/IMvigor210CoreBiologies",
    dependencies = NA,
    upgrade = "never"
  )
}

#=======================
# Load and export the dataset
#=======================
library(IMvigor210CoreBiologies)
library(SummarizedExperiment)

data("cds", package = "IMvigor210CoreBiologies")

# Extract gene counts and clinical metadata
expression <- counts(cds)
clinical <- as.data.frame(colData(cds))

# Verify dimensions
print(dim(expression))
print(dim(clinical))

# Verify sample alignment
stopifnot(identical(
  colnames(expression),
  rownames(clinical)
))

# Check response labels
print(table(clinical$binaryResponse, useNA = "ifany"))

# Export for Python
write.csv(expression, file.path(out_dir, "imvigor210_counts.csv"))
write.csv(clinical, file.path(out_dir, "imvigor210_clinical.csv"))
cat("Wrote CSV files to", normalizePath(out_dir), "\n")
