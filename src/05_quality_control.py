
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 05: Quality Control
Part 1: Data integrity and sample alignment

Purpose:
Check expression matrix dimensions, missing values,
sample identifiers, and agreement with sample metadata.

Inputs:
data/processed/expression_matrix.csv
data/processed/sample_metadata.csv
"""
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
from pathlib import Path

# STEP 1: Locate the project files

PROJECT_DIR = Path(__file__).resolve().parent.parent

EXPRESSION_FILE = (
    PROJECT_DIR / "data" / "processed" / "expression_matrix.csv"
)

METADATA_FILE = (
    PROJECT_DIR / "data" / "processed" / "sample_metadata.csv"
)


# STEP 2: Load both datasets

print("Loading datasets...")

expression_df = pd.read_csv(EXPRESSION_FILE, index_col=0)

metadata_df = pd.read_csv(METADATA_FILE)

print("\nExpression matrix shape:", expression_df.shape)

print("Metadata shape:", metadata_df.shape)


# STEP 3: Check missing values

print("\nMissing expression values:")
print(expression_df.isna().sum().sum())

print("\nMissing metadata values:")
print(metadata_df.isna().sum().sum())


# STEP 4: Check duplicate identifiers

print("\nDuplicate probe IDs:")
print(expression_df.index.duplicated().sum())

print("\nDuplicate sample IDs:")
print(metadata_df["GSM_ID"].duplicated().sum())


# STEP 5: Verify sample alignment

expression_samples = set(expression_df.columns)

metadata_samples = set(metadata_df["GSM_ID"])

print("\nSamples missing from expression matrix:")
print(metadata_samples - expression_samples)

print("\nExtra samples in expression matrix:")
print(expression_samples - metadata_samples)


# STEP 6: Verify the expected dimensions

assert expression_df.shape == (48803, 69), \
    "Unexpected expression matrix dimensions!"

assert len(metadata_df) == 69, \
    "Unexpected metadata sample count!"

assert expression_df.index.is_unique, \
    "Duplicate probe identifiers detected!"

assert metadata_df["GSM_ID"].is_unique, \
    "Duplicate metadata sample identifiers detected!"

assert expression_df.columns.is_unique, \
    "Duplicate expression sample identifiers detected!"

assert expression_samples == metadata_samples, \
    "Expression samples and metadata do not match!"

print("\nData integrity checks passed!")

# STEP 7: Visualise expression distributions

print("\nGenerating expression distribution boxplot...")

FIGURES_DIR = PROJECT_DIR / "results" / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

plt.figure(figsize=(20, 7))

sns.boxplot(
    data=expression_df,
    color="skyblue",
    showfliers=False
)

plt.title("GSE80614: Expression Distribution Across 69 Samples")
plt.xlabel("GEO Sample ID")
plt.ylabel("Processed Expression Value")

plt.xticks(rotation=90, fontsize=6)
plt.tight_layout()

OUTPUT_PLOT = FIGURES_DIR / "expression_boxplot.png"

plt.savefig(OUTPUT_PLOT, dpi=300)
plt.close()

print("Boxplot saved successfully!")
print("Location:", OUTPUT_PLOT)