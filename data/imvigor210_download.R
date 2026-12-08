# ================================================================================================
# R script to download IMvigor210 dataset and export as CSV files for downstream python analysis. 
# ================================================================================================

# Install package managers
install.packages(c("BiocManager", "remotes"))

# Install required Bioconductor dependencies
BiocManager::install(c(
  "Biobase", "DESeq2", "SummarizedExperiment",
  "S4Vectors", "biomaRt", "edgeR", "limma"
))

# Install maintained IMvigor210 package
remotes::install_github(
  "BioInfoCloud/IMvigor210CoreBiologies",
  dependencies = NA,
  upgrade = "never"
)

#=======================
# Load and Export the dataset
#=======================
library(IMvigor210CoreBiologies)
library(SummarizedExperiment)

# Load data
data("cds", package = "IMvigor210CoreBiologies")

# Extract gene counts and clinical metadata
expression <- counts(cds)
clinical <- as.data.frame(colData(cds))

# Verify dimensions
dim(expression)
dim(clinical)

# Verify sample alignment
stopifnot(identical(
  colnames(expression),
  rownames(clinical)
))

# Check response labels
table(clinical$binaryResponse, useNA = "ifany")

# Export for Python
write.csv(expression, "imvigor210_counts.csv")
write.csv(clinical, "imvigor210_clinical.csv")
