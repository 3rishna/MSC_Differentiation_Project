
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 12: Probe Filtering

Purpose:
Retain probes detected in at least one sample
using the original study's detection criterion.

Inputs:
data/processed/expression_matrix.csv
results/tables/detection_summary.csv

Output:
data/processed/filtered_expression_matrix.csv

Note:
Original expression data remains unchanged.
"""

from pathlib import Path
import pandas as pd

# STEP 1: Define file paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

EXPRESSION_FILE = (
    PROJECT_DIR / "data" / "processed"
    / "expression_matrix.csv"
)

DETECTION_FILE = (
    PROJECT_DIR / "results" / "tables"
    / "detection_summary.csv"
)

OUTPUT_FILE = (
    PROJECT_DIR / "data" / "processed"
    / "filtered_expression_matrix.csv"
)

# STEP 2: Load existing results

print("Loading expression matrix and detection summary...")

expression_df = pd.read_csv(
    EXPRESSION_FILE,
    index_col=0
)

detection_df = pd.read_csv(
    DETECTION_FILE
)

print("Original matrix shape:", expression_df.shape)

# STEP 3: Identify probes detected at least once

detected_probes = detection_df.loc[
    detection_df["Samples_Detected"] >= 1,
    "Probe_ID"
]

print("Probes meeting detection criterion:", len(detected_probes))

# STEP 4: Validate probe identifiers

assert detection_df["Probe_ID"].is_unique, \
    "Duplicate probe identifiers in detection summary!"

assert set(detection_df["Probe_ID"]) == set(expression_df.index), \
    "Detection and expression probe identifiers do not match!"

# STEP 5: Filter expression matrix

filtered_df = expression_df.loc[
    expression_df.index.isin(detected_probes)
].copy()

print("Filtered matrix shape:", filtered_df.shape)

# STEP 6: Validate results

assert filtered_df.shape[1] == 69, \
    "Sample count changed during filtering!"

assert len(filtered_df) == len(detected_probes), \
    "Unexpected number of retained probes!"

assert filtered_df.index.is_unique, \
    "Duplicate probes detected!"

print("Validation passed!")

# STEP 7: Save filtered expression matrix

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

filtered_df.to_csv(
    OUTPUT_FILE,
    index_label="Probe_ID"
)

print("\nFiltered expression matrix saved!")
print("Location:", OUTPUT_FILE)

print("\nScript 12 completed successfully!")
