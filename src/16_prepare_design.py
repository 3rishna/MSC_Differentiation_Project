
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 16: Prepare Experimental Design

Purpose:
Organise samples by lineage and time point,
verify group sizes, and prepare planned comparisons.

Input:
data/processed/sample_metadata.csv

Outputs:
results/tables/experimental_design.csv
results/tables/planned_comparisons.csv

Note:
This script does not perform statistical testing.
"""

from pathlib import Path
import pandas as pd

# STEP 1: Define paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

METADATA_FILE = (
    PROJECT_DIR / "data" / "processed" / "sample_metadata.csv"
)

TABLES_DIR = PROJECT_DIR / "results" / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

# STEP 2: Load metadata

print("Loading sample metadata...")

metadata_df = pd.read_csv(METADATA_FILE)

assert len(metadata_df) == 69, "Expected 69 samples!"
assert metadata_df["GSM_ID"].is_unique, "Duplicate sample IDs!"

print("Total samples:", len(metadata_df))

# STEP 3: Create experimental group labels

design_df = metadata_df.copy()

lineage_codes = {
    "Adipogenic": "AD",
    "Osteogenic": "OS"
}

design_df["Lineage_Code"] = (
    design_df["Differentiation_Type"].map(lineage_codes)
)

assert design_df["Lineage_Code"].notna().all(), (
    "Unknown differentiation type detected!"
)

design_df["Time_Label"] = (
    design_df["Time_Hours"].map(lambda t: f"{t:g}h")
)

design_df["Group"] = (
    design_df["Lineage_Code"]
    + "_"
    + design_df["Time_Label"]
)

# Flag undifferentiated baseline samples

design_df["Is_Baseline"] = design_df["Time_Hours"] == 0

# STEP 4: Sort and inspect the design table

design_df = design_df.sort_values(
    ["Differentiation_Type", "Time_Hours", "Replicate"]
).reset_index(drop=True)

print("\nFirst ten design records:")
print(
    design_df[
        ["GSM_ID", "Sample_Name", "Group", "Replicate"]
    ].head(10).to_string(index=False)
)

# STEP 5: Check biological replicate counts

print("\n=== EXPERIMENTAL GROUP SIZES ===")

group_counts = design_df.groupby(
    ["Differentiation_Type", "Time_Hours"]
).size()

print(group_counts.to_string())

assert len(group_counts) == 23, (
    "Unexpected number of experimental groups!"
)

assert group_counts.eq(3).all(), (
    "Expected three biological samples per group!"
)

# STEP 6: Verify baseline samples

baseline_df = design_df[design_df["Is_Baseline"]]

assert len(baseline_df) == 6, (
    "Expected six undifferentiated baseline samples!"
)

print("\n=== BASELINE SAMPLES ===")
print(
    baseline_df[
        ["GSM_ID", "Sample_Name", "Group"]
    ].to_string(index=False)
)

# STEP 7: Define preliminary comparisons

early_times = [0.5, 1, 2, 3, 6, 12, 24]

comparisons = []

for time in early_times:
    time_label = f"{time:g}h"

    comparisons.append({
        "Comparison": f"AD_{time_label}_vs_AD_0h",
        "Treatment_Group": f"AD_{time_label}",
        "Reference_Group": "AD_0h",
        "Purpose": "Adipogenic response relative to baseline"
    })

    comparisons.append({
        "Comparison": f"OS_{time_label}_vs_OS_0h",
        "Treatment_Group": f"OS_{time_label}",
        "Reference_Group": "OS_0h",
        "Purpose": "Osteogenic response relative to baseline"
    })

    comparisons.append({
        "Comparison": f"AD_{time_label}_vs_OS_{time_label}",
        "Treatment_Group": f"AD_{time_label}",
        "Reference_Group": f"OS_{time_label}",
        "Purpose": "Compare differentiation conditions at matched time"
    })

comparisons_df = pd.DataFrame(comparisons)

# STEP 8: Verify all comparison groups exist

available_groups = set(design_df["Group"])

required_groups = set(
    comparisons_df["Treatment_Group"]
) | set(
    comparisons_df["Reference_Group"]
)

assert required_groups.issubset(available_groups), (
    "Some planned comparison groups are missing!"
)

print("\nPlanned comparisons:", len(comparisons_df))

print("\nFirst six comparisons:")
print(comparisons_df.head(6).to_string(index=False))

# STEP 9: Save outputs

design_output = TABLES_DIR / "experimental_design.csv"
comparisons_output = TABLES_DIR / "planned_comparisons.csv"

design_df.to_csv(design_output, index=False)
comparisons_df.to_csv(comparisons_output, index=False)

print("\nExperimental design saved:", design_output)
print("Planned comparisons saved:", comparisons_output)

print("\nScript 16 completed successfully!")
