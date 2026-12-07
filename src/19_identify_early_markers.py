
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 19: Identify Early Candidate Markers

Purpose:
Find probes with significant, directionally consistent
interaction effects at consecutive early time points.

Inputs:
results/tables/differential_expression/Interaction_*.csv

Outputs:
results/tables/early_candidate_probes.csv
results/tables/early_candidate_genes.csv

Important:
This is exploratory prioritisation, not validation.
Positive Delta_VST means a larger AD response
relative to the OS response, not necessarily
higher absolute expression in AD.
"""

from pathlib import Path
import pandas as pd

# STEP 1: Define project paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

DE_DIR = (
    PROJECT_DIR / "results" / "tables"
    / "differential_expression"
)

OUTPUT_DIR = PROJECT_DIR / "results" / "tables"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# STEP 2: Define early time points

TIMES = [0.5, 1, 2, 3, 6]
FDR_THRESHOLD = 0.05

# STEP 3: Load interaction results

tables = []

for time in TIMES:
    filename = DE_DIR / f"Interaction_{time:g}h.csv"

    df = pd.read_csv(filename)

    required = {
        "Probe_ID", "Symbol", "Delta_VST", "adj.P.Val"
    }

    if not required.issubset(df.columns):
        raise ValueError(f"Missing columns in {filename}")

    if df["Probe_ID"].duplicated().any():
        raise ValueError(f"Duplicate probes in {filename}")

    df["Time_Hours"] = time

    tables.append(
        df[
            [
                "Probe_ID",
                "Symbol",
                "Time_Hours",
                "Delta_VST",
                "adj.P.Val",
            ]
        ]
    )

data = pd.concat(tables, ignore_index=True)

print("Total time-point records:", len(data))
print("Unique probes:", data["Probe_ID"].nunique())

# STEP 4: Identify persistent interaction signals

candidates = []

for probe_id, group in data.groupby("Probe_ID"):

    group = group.set_index("Time_Hours")

    significant_times = []

    for time in TIMES:
        row = group.loc[time]

        if pd.notna(row["adj.P.Val"]) and (
            row["adj.P.Val"] < FDR_THRESHOLD
        ):
            significant_times.append(time)

    # Find the earliest consecutive significant pair
    # with the same effect direction.
    qualifying_pair = None

    for first, second in zip(TIMES[:-1], TIMES[1:]):

        if (
            first in significant_times
            and second in significant_times
        ):
            first_effect = group.loc[first, "Delta_VST"]
            second_effect = group.loc[second, "Delta_VST"]

            if first_effect * second_effect > 0:
                qualifying_pair = (first, second)
                break

    if qualifying_pair is None:
        continue

    first, second = qualifying_pair

    first_row = group.loc[first]
    second_row = group.loc[second]

    symbol = first_row["Symbol"]

    if pd.isna(symbol) or not str(symbol).strip():
        symbol = ""

    direction = (
        "Greater_AD_response"
        if first_row["Delta_VST"] > 0
        else "Greater_OS_response"
    )

    candidates.append({
        "Probe_ID": probe_id,
        "Symbol": symbol,
        "Earliest_Time_Hours": first,
        "Confirming_Time_Hours": second,
        "Direction": direction,
        "Delta_VST_First": first_row["Delta_VST"],
        "Delta_VST_Second": second_row["Delta_VST"],
        "FDR_First": first_row["adj.P.Val"],
        "FDR_Second": second_row["adj.P.Val"],
        "Significant_Early_Timepoints": len(
            significant_times
        ),
    })

# STEP 5: Save candidate probes

candidate_columns = [
    "Probe_ID", "Symbol",
    "Earliest_Time_Hours",
    "Confirming_Time_Hours", "Direction",
    "Delta_VST_First", "Delta_VST_Second",
    "FDR_First", "FDR_Second",
    "Significant_Early_Timepoints",
]

candidate_df = pd.DataFrame(
    candidates, columns=candidate_columns
)

candidate_df = candidate_df.sort_values(
    [
        "Earliest_Time_Hours",
        "FDR_Second",
        "Probe_ID",
    ]
).reset_index(drop=True)

probe_output = OUTPUT_DIR / "early_candidate_probes.csv"

candidate_df.to_csv(probe_output, index=False)

# STEP 6: Prepare gene-level review table

annotated_df = candidate_df[
    candidate_df["Symbol"] != ""
].copy()

gene_rows = []

for symbol, group in annotated_df.groupby("Symbol"):

    directions = sorted(group["Direction"].unique())

    gene_rows.append({
        "Symbol": symbol,
        "Earliest_Time_Hours": group[
            "Earliest_Time_Hours"
        ].min(),
        "Candidate_Probes": len(group),
        "Probe_IDs": "; ".join(
            sorted(group["Probe_ID"].astype(str))
        ),
        "Direction": (
            directions[0]
            if len(directions) == 1
            else "Discordant_probes"
        ),
        "Best_FDR_Second": group[
            "FDR_Second"
        ].min(),
    })

gene_columns = [
    "Symbol", "Earliest_Time_Hours",
    "Candidate_Probes", "Probe_IDs",
    "Direction", "Best_FDR_Second",
]

gene_df = pd.DataFrame(gene_rows, columns=gene_columns)

gene_df = gene_df.sort_values(
    ["Earliest_Time_Hours", "Best_FDR_Second", "Symbol"]
).reset_index(drop=True)

gene_output = OUTPUT_DIR / "early_candidate_genes.csv"

gene_df.to_csv(gene_output, index=False)

# STEP 7: Display summary

print("\n=== EARLY CANDIDATE SUMMARY ===")

print("Candidate probes:", len(candidate_df))
print("Annotated candidate genes:", len(gene_df))

print("\nEarliest qualifying times:")
print(
    candidate_df["Earliest_Time_Hours"]
    .value_counts()
    .sort_index()
)

print("\nDirection summary:")
print(candidate_df["Direction"].value_counts())

print("\nFirst 10 candidate genes:")
print(gene_df.head(10).to_string(index=False))

print("\nSaved:", probe_output)
print("Saved:", gene_output)

print("\nScript 19 completed successfully!")
