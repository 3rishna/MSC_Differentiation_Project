
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 10: Inspect Experimental Design

Purpose:
Examine the original study design, sample treatment
protocols, and expression data processing methods.

Input:
data/raw/GSE80614_family.soft.gz

Output:
Information displayed in the terminal.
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

# STEP 3: Inspect the overall experimental design

print("\n=== OVERALL STUDY DESIGN ===")

for value in gse.metadata.get("overall_design", []):
    print(value)

# STEP 4: Inspect selected samples

sample_ids = {
    "Adipogenic baseline": "GSM2131663",
    "Osteogenic baseline": "GSM2131696",
    "Adipogenic 24h": "GSM2131684",
    "Osteogenic 24h": "GSM2131717"
}

for label, gsm_id in sample_ids.items():

    sample = gse.gsms[gsm_id]

    print(f"\n=== {label}: {gsm_id} ===")

    for field in [
        "title",
        "source_name_ch1",
        "treatment_protocol_ch1",
        "growth_protocol_ch1",
        "data_processing"
    ]:
        print(f"\n{field}:")

        values = sample.metadata.get(field, [])

        for value in values:
            print(value)

print("\nExperimental design inspection completed!")
