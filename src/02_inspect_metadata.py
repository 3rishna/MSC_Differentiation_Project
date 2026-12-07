
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 02: Inspect sample metadata

Purpose:
Understand the metadata available for each GEO sample.
"""

import GEOparse
from pathlib import Path

# Find the project folder
PROJECT_DIR = Path(__file__).resolve().parent.parent

# Locate the already-downloaded dataset
SOFT_FILE = PROJECT_DIR / "data" / "raw" / "GSE80614_family.soft.gz"

# Read the dataset without downloading it again
print("Reading GSE80614...")

gse = GEOparse.get_GEO(
    filepath=str(SOFT_FILE),
    silent=True
)

print("Total samples:", len(gse.gsms))

# Select the first sample
first_gsm_id = list(gse.gsms.keys())[0]
first_sample = gse.gsms[first_gsm_id]

# Display its metadata
print("\nFirst sample ID:", first_gsm_id)

print("\nAvailable metadata fields:")
for field in first_sample.metadata:
    print(field)

print("\nSample title:")
print(first_sample.metadata.get("title"))

print("\nSample characteristics:")
print(first_sample.metadata.get("characteristics_ch1"))

print("\nAll sample IDs and titles:")
print("-" * 50)

for gsm_id, sample in gse.gsms.items():
    title = sample.metadata.get("title", ["Unknown"])[0]
    print(gsm_id, ":", title)