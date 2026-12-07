"""
Project: Identification and Cross-Dataset Validation of
Early Molecular Markers of Osteogenic and Adipogenic
Differentiation in Human Mesenchymal Stem Cells

Dataset: GSE80614
Script: 03_create_metadata.py

Purpose:
Extract and classify all 69 samples from GSE80614.

Input:
data/raw/GSE80614_family.soft.gz

Output:
data/processed/sample_metadata.csv
"""

import GEOparse
import pandas as pd
import re
from pathlib import Path


# STEP 1: Define file paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

SOFT_FILE = PROJECT_DIR / "data" / "raw" / "GSE80614_family.soft.gz"

OUTPUT_FILE = PROJECT_DIR / "data" / "processed" / "sample_metadata.csv"


# STEP 2: Define a function to interpret sample names

def parse_sample_name(title):

    pattern = r"^(AD|OS)_(\d+)(hr|d)-(\d+)$"

    match = re.fullmatch(pattern, title)

    if match is None:
        raise ValueError(f"Unexpected sample name: {title}")

    lineage, time_value, unit, replicate = match.groups()

    differentiation_type = {
        "AD": "Adipogenic",
        "OS": "Osteogenic"
    }[lineage]

    if unit == "hr":
        time_hours = 0.5 if time_value == "05" else int(time_value)
    else:
        time_hours = int(time_value) * 24

    return differentiation_type, time_hours, int(replicate)


# STEP 3: Read the downloaded GEO dataset

print("Reading GSE80614...")

gse = GEOparse.get_GEO(
    filepath=str(SOFT_FILE),
    silent=True
)

print("Samples loaded:", len(gse.gsms))


# STEP 4: Extract and classify every sample

sample_records = []

for gsm_id, sample in gse.gsms.items():

    sample_title = sample.metadata.get("title", ["Unknown"])[0]

    differentiation_type, time_hours, replicate = parse_sample_name(
        sample_title
    )

    sample_records.append({
        "GSM_ID": gsm_id,
        "Sample_Name": sample_title,
        "Differentiation_Type": differentiation_type,
        "Time_Hours": time_hours,
        "Replicate": replicate
    })


# STEP 5: Convert extracted information into a DataFrame

metadata_df = pd.DataFrame(sample_records)

print("\nFirst five samples:")
print(metadata_df.head())


# STEP 6: Validate the metadata

assert len(metadata_df) == 69, "Unexpected sample count!"

assert metadata_df["GSM_ID"].is_unique, "Duplicate GSM IDs found!"

assert metadata_df["Sample_Name"].notna().all(), "Missing sample titles!"

assert metadata_df["Differentiation_Type"].value_counts().to_dict() == {
    "Adipogenic": 36,
    "Osteogenic": 33
}, "Unexpected differentiation group counts!"

assert metadata_df.groupby(
    ["Differentiation_Type", "Time_Hours"]
).size().eq(3).all(), "Unexpected replicate counts!"

print("\nValidation passed!")


# STEP 7: Save the completed metadata CSV

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

metadata_df.to_csv(OUTPUT_FILE, index=False)

print("\nMetadata saved successfully!")
print("File:", OUTPUT_FILE)
print("Total rows:", len(metadata_df))


# STEP 8: Display experimental group summaries

print("\nSamples by differentiation type:")
print(metadata_df["Differentiation_Type"].value_counts())

print("\nSamples by differentiation type and time:")
print(
    metadata_df.groupby(
        ["Differentiation_Type", "Time_Hours"]
    ).size()
)

print("\nScript 03 completed successfully!")