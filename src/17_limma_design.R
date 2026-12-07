# Project: MSC Differentiation Analysis
# Dataset: GSE80614
# Script 17: Prepare limma design matrix
#
# Purpose:
# Align expression samples with experimental groups
# and validate the statistical design.
#
# No differential-expression testing is performed.

library(limma)

# STEP 1: Identify project directory

project_dir <- getwd()

expression_file <- file.path(
  project_dir, "data", "processed",
  "filtered_expression_matrix.csv"
)

design_file <- file.path(
  project_dir, "results", "tables",
  "experimental_design.csv"
)

output_dir <- file.path(
  project_dir, "results", "tables"
)

dir.create(output_dir, recursive = TRUE,
           showWarnings = FALSE)

# STEP 2: Load expression and sample data

cat("Loading datasets...\n")

expression <- read.csv(
  expression_file,
  row.names = 1,
  check.names = FALSE
)

samples <- read.csv(
  design_file,
  stringsAsFactors = FALSE
)

cat("Full expression matrix:",
    dim(expression), "\n")

cat("Total metadata samples:",
    nrow(samples), "\n")

# STEP 3: Keep early samples (0–24 hours)

samples <- samples[
  samples$Time_Hours <= 24, ,
  drop = FALSE
]

cat("Early samples:", nrow(samples), "\n")

stopifnot(nrow(samples) == 48)
stopifnot(!anyDuplicated(samples$GSM_ID))

# STEP 4: Align expression columns to metadata

stopifnot(
  all(samples$GSM_ID %in% colnames(expression))
)

expression <- expression[
  , samples$GSM_ID, drop = FALSE
]

stopifnot(
  identical(colnames(expression), samples$GSM_ID)
)

stopifnot(!anyNA(expression))

expression <- as.matrix(expression)
storage.mode(expression) <- "double"

cat("Early expression matrix:",
    dim(expression), "\n")

# STEP 5: Prepare group labels

group <- factor(samples$Group)

cat("\nExperimental groups:\n")
print(table(group))

# STEP 6: Construct limma design matrix

design <- model.matrix(~ 0 + group)

colnames(design) <- sub(
  "^group", "", colnames(design)
)

rownames(design) <- samples$GSM_ID

cat("\nDesign matrix dimensions:\n")
print(dim(design))

cat("\nDesign matrix columns:\n")
print(colnames(design))

# STEP 7: Validate statistical design

stopifnot(nrow(design) == 48)
stopifnot(ncol(design) == 16)

stopifnot(qr(design)$rank == ncol(design))

stopifnot(all(rowSums(design) == 1))

stopifnot(all(colSums(design) == 3))

cat("\nDesign validation passed!\n")

# STEP 8: Save design matrix

write.csv(
  design,
  file.path(output_dir, "limma_design_matrix.csv"),
  row.names = TRUE
)

# STEP 9: Record software versions

cat("\nR version:",
    as.character(getRversion()), "\n")

cat("limma version:",
    as.character(packageVersion("limma")), "\n")

cat("\nScript 17 completed successfully!\n")