
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 13: Inspect Platform Annotation

Purpose:
Identify the columns available for mapping
Illumina microarray probes to human genes.

Input:
data/raw/GSE80614_family.soft.gz

Output:
Platform information displayed in the terminal.
"""

from pathlib import Path
import GEOparse

# STEP 1: Locate the dataset

PROJECT_DIR = Path(__file__).resolve().parent.parent

SOFT_FILE = (
    PROJECT_DIR / "data" / "raw"
    / "GSE80614_family.soft.gz"
)

# STEP 2: Load the dataset

print("Loading GSE80614...")

gse = GEOparse.get_GEO(
    filepath=str(SOFT_FILE),
    silent=True
)

# STEP 3: Inspect platform information

print("\nAvailable platforms:")
print(list(gse.gpls.keys()))

platform = gse.gpls["GPL6947"]

print("\nPlatform title:")
print(platform.metadata.get("title"))

print("\nPlatform annotation table shape:")
print(platform.table.shape)

print("\nAvailable annotation columns:")
print(platform.table.columns.tolist())

print("\nFirst five annotation records:")
print(platform.table.head().to_string(index=False))

print("\nScript 13 inspection completed!")
