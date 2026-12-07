
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 11: Detection P-Value Analysis

Purpose:
Examine how frequently microarray probes are detected.

Input:
data/raw/GSE80614_family.soft.gz

Output:
results/tables/detection_summary.csv

Note:
This script does not filter or modify expression values.
"""

from pathlib import Path
import GEOparse
import pandas as pd

# STEP 1: Define paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

SOFT_FILE = (
    PROJECT_DIR / "data" / "raw" /
    "GSE80614_family.soft.gz"
)

OUTPUT_FILE = (
    PROJECT_DIR / "results" / "tables" /
    "detection_summary.csv"
)

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

# STEP 2: Load the GEO dataset

print("Loading GSE80614...")

gse = GEOparse.get_GEO(
    filepath=str(SOFT_FILE),
    silent=True
)

# STEP 3: Extract detection p-values

print("\nExtracting detection p-values...")

detection_df = gse.pivot_samples(
    values="Detection Pval"
)

print("Detection matrix shape:", detection_df.shape)

assert detection_df.shape == (48803, 69), \
    "Unexpected detection matrix dimensions!"

print("Missing detection values:",
      detection_df.isna().sum().sum())

assert detection_df.notna().all().all(), \
    "Missing detection values found!"

# STEP 4: Apply detection threshold

THRESHOLD = 0.01

detected = detection_df < THRESHOLD

# Count how many samples detect each probe
detection_count = detected.sum(axis=1)

# STEP 5: Calculate summary statistics

total_probes = len(detection_count)

detected_once = (detection_count >= 1).sum()

detected_three = (detection_count >= 3).sum()

detected_half = (detection_count >= 35).sum()

detected_all = (detection_count == 69).sum()

never_detected = (detection_count == 0).sum()

print("\n=== DETECTION SUMMARY ===")

print("Total probes:", total_probes)
print("Detected in at least 1 sample:", detected_once)
print("Detected in at least 3 samples:", detected_three)
print("Detected in at least 35 samples:", detected_half)
print("Detected in all 69 samples:", detected_all)
print("Never detected:", never_detected)

# STEP 6: Save probe detection summary

summary_df = pd.DataFrame({
    "Probe_ID": detection_count.index,
    "Samples_Detected": detection_count.values,
    "Detected_At_Least_Once": (
        detection_count.values >= 1
    )
})

summary_df.to_csv(OUTPUT_FILE, index=False)

print("\nDetection summary saved!")
print("Location:", OUTPUT_FILE)

print("\nScript 11 completed successfully!")
