
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 04: Inspect and extract gene expression data

Purpose:
Inspect the structure of the microarray expression data.

Input:
data/raw/GSE80614_family.soft.gz

Planned output:
data/processed/expression_matrix.csv
"""

import GEOparse
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent

SOFT_FILE = PROJECT_DIR / "data" / "raw" / "GSE80614_family.soft.gz"

print("Loading GSE80614...")

gse = GEOparse.get_GEO(
    filepath=str(SOFT_FILE),
    silent=True
)

first_gsm_id = list(gse.gsms.keys())[0]
first_sample = gse.gsms[first_gsm_id]

print("\nSample ID:", first_gsm_id)

print("\nExpression table shape:")
print(first_sample.table.shape)

print("\nExpression table columns:")
print(first_sample.table.columns.tolist())

print("\nFirst five rows:")
print(first_sample.table.head())

# STEP 5: Combine expression values from all samples

print("\nBuilding expression matrix...")

expression_df = gse.pivot_samples(values="VALUE")

print("\nExpression matrix shape:")
print(expression_df.shape)

print("\nFirst five rows and five columns:")
print(expression_df.iloc[:5, :5])

# STEP 6: Validate the expression matrix

assert expression_df.shape == (48803, 69), (
    f"Unexpected matrix shape: {expression_df.shape}"
)

assert expression_df.index.is_unique, "Duplicate probe IDs found!"

assert expression_df.columns.is_unique, "Duplicate sample IDs found!"

print("\nMissing values:", expression_df.isna().sum().sum())

print("Validation passed!")

# STEP 7: Save the expression matrix

OUTPUT_FILE = PROJECT_DIR / "data" / "processed" / "expression_matrix.csv"

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

expression_df.to_csv(OUTPUT_FILE, index_label="Probe_ID")

print("\nExpression matrix saved!")
print("Location:", OUTPUT_FILE)

