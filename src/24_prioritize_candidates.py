
"""
Script 24 — Prioritise Early Marker Candidates

Purpose:
Combine early discovery evidence and independent
cross-dataset directional-support status.

Inputs:
- early_candidate_genes.csv
- cross_dataset_gene_summary.csv

Outputs:
- prioritized_early_candidates.csv
- top_20_early_candidates.csv

This is exploratory ranking, not a validated
biomarker performance score.
"""

from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "results" / "tables"

# STEP 1: Load existing results

early = pd.read_csv(
    TABLES / "early_candidate_genes.csv"
)

validation = pd.read_csv(
    TABLES / "cross_dataset_gene_summary.csv"
)

# STEP 2: Verify required columns

assert {
    "Symbol", "Earliest_Time_Hours",
    "Candidate_Probes", "Direction",
    "Best_FDR_Second", "Probe_IDs"
}.issubset(early.columns)

assert {
    "Symbol", "Matched", "All_Probes_Supportive"
}.issubset(validation.columns)

assert early["Symbol"].is_unique
assert validation["Symbol"].is_unique

# STEP 3: Combine results

combined = early.merge(
    validation[
        ["Symbol", "Matched", "All_Probes_Supportive"]
    ],
    on="Symbol",
    how="left",
    validate="one_to_one"
)

combined["Matched"] = (
    combined["Matched"].fillna(False).astype(bool)
)

combined["All_Probes_Supportive"] = (
    combined["All_Probes_Supportive"]
    .fillna(False)
    .astype(bool)
)

# STEP 4: Identify probe-level direction conflicts

combined["Probe_Direction_Consistent"] = (
    combined["Direction"] != "Discordant_probes"
)

# STEP 5: Assign descriptive evidence categories

def classify(row):

    if not row["Probe_Direction_Consistent"]:
        return "Review_conflicting_early_probes"

    if row["All_Probes_Supportive"]:
        return "Cross_dataset_directional_support"

    if row["Matched"]:
        return "Matched_without_directional_support"

    return "Not_matched_in_validation"


combined["Evidence_Category"] = combined.apply(
    classify, axis=1
)

# STEP 6: Rank candidates

# First favour cross-dataset directional support.
# Within a category, favour earlier qualifying
# discovery times and smaller confirming FDR.
# This ordering is a heuristic, not a probability
# or independent validation statistic.

priority_order = {
    "Cross_dataset_directional_support": 0,
    "Matched_without_directional_support": 1,
    "Not_matched_in_validation": 2,
    "Review_conflicting_early_probes": 3,
}

combined["Priority_Order"] = (
    combined["Evidence_Category"]
    .map(priority_order)
)

combined = combined.sort_values(
    [
        "Priority_Order",
        "Earliest_Time_Hours",
        "Best_FDR_Second",
        "Symbol"
    ]
).reset_index(drop=True)

combined.insert(
    0, "Exploratory_Rank",
    range(1, len(combined) + 1)
)

# STEP 7: Save complete table

complete_file = (
    TABLES / "prioritized_early_candidates.csv"
)

combined.to_csv(complete_file, index=False)

# STEP 8: Save top 20

top20 = combined.head(20).copy()

top20_file = TABLES / "top_20_early_candidates.csv"

top20.to_csv(top20_file, index=False)

# STEP 9: Display summary

print("=== EARLY CANDIDATE PRIORITISATION ===")

print("Total candidate genes:", len(combined))

print("\nEvidence categories:")
print(
    combined["Evidence_Category"]
    .value_counts()
    .to_string()
)

print("\nTop 20 candidates:")
print(
    top20[
        [
            "Exploratory_Rank",
            "Symbol",
            "Earliest_Time_Hours",
            "Direction",
            "Evidence_Category"
        ]
    ].to_string(index=False)
)

print("\nSaved:", complete_file)
print("Saved:", top20_file)

print("\nScript 24 completed successfully!")
