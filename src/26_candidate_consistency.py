"""
Script 26 — Candidate Consistency Review

Purpose:
Review whether early lineage-associated response
directions agree with later direct AD-vs-OS
expression differences.

This is a descriptive quality check, not
formal independent early-time validation.

Outputs:
- results/tables/final_candidate_consistency.csv
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "results" / "tables"

# STEP 1: Load results

early = pd.read_csv(
    TABLES / "top_20_early_candidates.csv"
)

comparison = pd.read_csv(
    TABLES / "cross_dataset_comparison.csv"
)

# STEP 2: Check required columns

required_early = {
    "Symbol", "Direction", "Earliest_Time_Hours"
}

required_comparison = {
    "Symbol", "Probe_ID", "Discovery_Difference",
    "H48_Difference", "H63_Difference"
}

assert required_early.issubset(early.columns)
assert required_comparison.issubset(comparison.columns)

assert early["Symbol"].is_unique

# STEP 3: Review gene directions

records = []

for _, gene in early.iterrows():

    symbol = gene["Symbol"]
    early_direction = gene["Direction"]

    subset = comparison[
        comparison["Symbol"] == symbol
    ]

    record = gene.to_dict()

    if subset.empty:
        record["Review_Status"] = "No matched evidence"
        records.append(record)
        continue

    # Direct AD-minus-OS values at 24 hours
    discovery_values = subset[
        "Discovery_Difference"
    ].dropna().to_numpy(dtype=float)

    # Validation donor differences at day 3
    h48 = subset["H48_Difference"].iloc[0]
    h63 = subset["H63_Difference"].iloc[0]

    if (
        len(discovery_values) == 0
        or not np.isfinite(h48)
        or not np.isfinite(h63)
    ):
        record["Review_Status"] = "Incomplete evidence"
        records.append(record)
        continue

    expected_sign = (
        1 if early_direction == "Greater_AD_response"
        else -1 if early_direction == "Greater_OS_response"
        else 0
    )

    discovery_consistent = bool(
        expected_sign != 0
        and np.all(discovery_values * expected_sign > 0)
    )

    donors_consistent = bool(
        h48 * expected_sign > 0
        and h63 * expected_sign > 0
    )

    record["Early_Direction_Agrees_With_24h"] = (
        discovery_consistent
    )

    record["Early_Direction_Agrees_With_Day3"] = (
        donors_consistent
    )

    record["H48_Difference"] = h48
    record["H63_Difference"] = h63

    if discovery_consistent and donors_consistent:
        record["Review_Status"] = (
            "Consistent across checked timepoints"
        )
    else:
        record["Review_Status"] = (
            "Temporal or directional disagreement"
        )

    records.append(record)

# STEP 4: Save results

result = pd.DataFrame(records)

output = TABLES / "final_candidate_consistency.csv"

result.to_csv(output, index=False)

# STEP 5: Summary

print("=== FINAL CANDIDATE CONSISTENCY ===")

print("Candidates reviewed:", len(result))

print("\nReview statuses:")
print(result["Review_Status"].value_counts())

print("\nTop 20 review:")
print(
    result[
        [
            "Symbol",
            "Earliest_Time_Hours",
            "Direction",
            "Review_Status"
        ]
    ].to_string(index=False)
)

print("\nSaved:", output)
print("\nScript 26 completed successfully!")