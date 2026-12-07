# Project: MSC Differentiation Analysis
# Dataset: GSE80614
# Script 18: Differential Expression Analysis
#
# Purpose:
# Fit limma models and test early differentiation
# changes using separate labelled baselines.
#
# Inputs:
# filtered_expression_matrix.csv
# experimental_design.csv
# probe_annotation.csv
#
# Outputs:
# results/tables/differential_expression/
# results/tables/DE_summary.csv

library(limma)

# STEP 1: File paths

project_dir <- getwd()

processed_dir <- file.path(project_dir, "data", "processed")
tables_dir <- file.path(project_dir, "results", "tables")
output_dir <- file.path(tables_dir, "differential_expression")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# STEP 2: Read data

cat("Loading data...\n")

expression <- read.csv(
  file.path(processed_dir, "filtered_expression_matrix.csv"),
  row.names = 1,
  check.names = FALSE
)

samples <- read.csv(
  file.path(tables_dir, "experimental_design.csv"),
  stringsAsFactors = FALSE
)

annotation <- read.csv(
  file.path(processed_dir, "probe_annotation.csv"),
  stringsAsFactors = FALSE
)

# STEP 3: Select early samples and align columns

samples <- samples[samples$Time_Hours <= 24, ]

stopifnot(nrow(samples) == 48)
stopifnot(!anyDuplicated(samples$GSM_ID))
stopifnot(all(samples$GSM_ID %in% colnames(expression)))

expression <- expression[, samples$GSM_ID, drop = FALSE]
expression <- as.matrix(expression)
storage.mode(expression) <- "double"

stopifnot(identical(colnames(expression), samples$GSM_ID))
stopifnot(!anyNA(expression))
stopifnot(nrow(expression) == 15962)

cat("Expression matrix:", dim(expression), "\n")

# STEP 4: Build design matrix

group <- factor(samples$Group)

design <- model.matrix(~ 0 + group)
colnames(design) <- sub("^group", "", colnames(design))

stopifnot(qr(design)$rank == ncol(design))

# STEP 5: Define statistical contrasts
# These use numeric vectors so group names
# containing decimal points work correctly.

times <- c(0.5, 1, 2, 3, 6, 12, 24)

contrasts_list <- list()

for (t in times) {

  label <- paste0(t, "h")

  ad <- paste0("AD_", label)
  os <- paste0("OS_", label)

  # Adipogenic response relative to its baseline
  v_ad <- setNames(rep(0, ncol(design)), colnames(design))
  v_ad[ad] <- 1
  v_ad["AD_0h"] <- -1

  # Osteogenic response relative to its baseline
  v_os <- setNames(rep(0, ncol(design)), colnames(design))
  v_os[os] <- 1
  v_os["OS_0h"] <- -1

  # Direct difference between the two conditions
  v_direct <- setNames(rep(0, ncol(design)), colnames(design))
  v_direct[ad] <- 1
  v_direct[os] <- -1

  contrasts_list[[paste0("AD_", label, "_vs_AD_0h")]] <- v_ad
  contrasts_list[[paste0("OS_", label, "_vs_OS_0h")]] <- v_os
  contrasts_list[[paste0("AD_vs_OS_", label)]] <- v_direct

  # Difference in changes relative to baseline
  contrasts_list[[paste0("Interaction_", label)]] <- v_ad - v_os
}

contrast_matrix <- do.call(cbind, contrasts_list)

stopifnot(nrow(contrast_matrix) == ncol(design))
stopifnot(ncol(contrast_matrix) == 28)
stopifnot(all(is.finite(contrast_matrix)))

cat("Statistical contrasts:", ncol(contrast_matrix), "\n")

# STEP 6: Fit limma model

cat("\nFitting limma model...\n")

fit <- lmFit(expression, design)
fit <- contrasts.fit(fit, contrast_matrix)
fit <- eBayes(fit)

# STEP 7: Prepare probe annotations

annotation <- annotation[
  match(rownames(expression), annotation$Probe_ID),
]

stopifnot(identical(
  annotation$Probe_ID,
  rownames(expression)
))

# STEP 8: Export results for every contrast

summary_records <- list()

for (contrast_name in colnames(contrast_matrix)) {

  results <- topTable(
    fit,
    coef = contrast_name,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )

  results$Probe_ID <- rownames(results)

  results <- merge(
    results,
    annotation[, c("Probe_ID", "Symbol", "Entrez_Gene_ID")],
    by = "Probe_ID",
    all.x = TRUE,
    sort = FALSE
  )

  # Values are differences on the VST expression scale.
  # They must not automatically be treated as log2FC.
  names(results)[names(results) == "logFC"] <- "Delta_VST"

  results <- results[order(results$P.Value), ]

  significant <- sum(
    results$adj.P.Val < 0.05,
    na.rm = TRUE
  )

  summary_records[[contrast_name]] <- data.frame(
    Comparison = contrast_name,
    Probes_Tested = nrow(results),
    Significant_Probes_FDR05 = significant
  )

  write.csv(
    results,
    file.path(output_dir, paste0(contrast_name, ".csv")),
    row.names = FALSE
  )

  cat(contrast_name, ":", significant,
      "significant probes\n")
}

# STEP 9: Save summary

summary_df <- do.call(rbind, summary_records)

write.csv(
  summary_df,
  file.path(tables_dir, "DE_summary.csv"),
  row.names = FALSE
)

cat("\nDifferential-expression analysis complete!\n")
cat("Summary:", file.path(tables_dir, "DE_summary.csv"), "\n")