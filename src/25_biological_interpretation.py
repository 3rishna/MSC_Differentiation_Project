
"""
Script 25 — Biological Interpretation

Purpose:
Combine prioritized early candidates with reviewed
biological literature and identify evidence gaps.

Input:
results/tables/top_20_early_candidates.csv

Output:
results/tables/biological_interpretation.csv

Important:
Literature evidence is independent of our expression
analysis. It does not establish marker validation.
"""

from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "results" / "tables"

# STEP 1: Load top 20 candidates

candidates = pd.read_csv(
    TABLES / "top_20_early_candidates.csv"
)

assert len(candidates) == 20
assert candidates["Symbol"].is_unique

# STEP 2: Curated literature evidence
# Only entries with checked publications are included.

literature = {
    "NR4A2": {
        "Biological_Context": "MSC differentiation regulation",
        "Evidence_Status": "Context-dependent evidence",
        "Interpretation": (
            "Functional studies implicate NR4A2 in MSC "
            "differentiation, but effects depend on model."
        ),
        "Reference_URL": (
            "https://doi.org/10.1155/2021/5592804"
        ),
    },

    "RASD1": {
        "Biological_Context": (
            "Glucocorticoid signalling and adipogenesis"
        ),
        "Evidence_Status": "Mechanistic evidence",
        "Interpretation": (
            "Experimental studies implicate RASD1 "
            "in adipogenesis and osteogenic balance."
        ),
        "Reference_URL": (
            "https://pubmed.ncbi.nlm.nih.gov/32335074/"
        ),
    },

    "CHMP1B": {
        "Biological_Context": "ESCRT-III / endosomal sorting",
        "Evidence_Status": "General function known",
        "Interpretation": (
            "Cellular function is established; a specific "
            "MSC lineage role requires further investigation."
        ),
        "Reference_URL": (
            "https://www.ncbi.nlm.nih.gov/gene/57132"
        ),
    },

    "EGR2": {
        "Biological_Context": (
            "Osteoprogenitor maintenance and survival"
        ),
        "Evidence_Status": "Mechanistic evidence",
        "Interpretation": (
            "EGR2 has been implicated in osteoprogenitor "
            "maintenance through EGFR-related signalling."
        ),
        "Reference_URL": (
            "https://pubmed.ncbi.nlm.nih.gov/23720781/"
        ),
    },

    "NR4A1": {
        "Biological_Context": (
            "Adipocyte progenitor differentiation"
        ),
        "Evidence_Status": "Context-dependent evidence",
        "Interpretation": (
            "NR4A1 participates in adipocyte progenitor "
            "regulation; reported effects depend on context."
        ),
        "Reference_URL": (
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC6205397/"
        ),
    },

    "HOXA5": {
        "Biological_Context": "Adipocyte differentiation",
        "Evidence_Status": "Mechanistic evidence",
        "Interpretation": (
            "Experimental evidence links HOXA5 "
            "to adipocyte differentiation."
        ),
        "Reference_URL": (
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC10453582/"
        ),
    },
}

# STEP 3: Attach evidence to all candidates

records = []

for _, row in candidates.iterrows():

    symbol = row["Symbol"]

    evidence = literature.get(
        symbol,
        {
            "Biological_Context": "Not yet reviewed",
            "Evidence_Status": "Literature review pending",
            "Interpretation": (
                "No reviewed publication entered yet."
            ),
            "Reference_URL": "",
        }
    )

    record = row.to_dict()
    record.update(evidence)

    records.append(record)

interpretation_df = pd.DataFrame(records)

# STEP 4: Save interpretation table

output = TABLES / "biological_interpretation.csv"

interpretation_df.to_csv(output, index=False)

# STEP 5: Display results

print("=== BIOLOGICAL INTERPRETATION ===")

print("Total candidates:", len(interpretation_df))

reviewed = (
    interpretation_df["Evidence_Status"]
    != "Literature review pending"
)

print("Candidates with reviewed references:", reviewed.sum())
print("Remaining literature reviews:", (~reviewed).sum())

print("\nInterpretation summary:")

print(
    interpretation_df[
        [
            "Exploratory_Rank",
            "Symbol",
            "Earliest_Time_Hours",
            "Direction",
            "Evidence_Status",
        ]
    ].to_string(index=False)
)

print("\nSaved:", output)

print("\nScript 25 completed successfully!")
