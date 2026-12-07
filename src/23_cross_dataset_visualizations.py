
"""
Project: MSC Differentiation Analysis
Script 23: Cross-Dataset Comparison Visualisations

Purpose:
Create research figures summarising candidate matching
and donor-level directional agreement.

Inputs:
- results/tables/early_candidate_genes.csv
- results/tables/cross_dataset_comparison.csv
- results/tables/cross_dataset_gene_summary.csv

Outputs:
- results/figures/cross_dataset_summary.png
- results/figures/validation_donor_agreement.png

Important:
Directional agreement is descriptive evidence.
It is not formal statistical replication.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# STEP 1: Define paths

PROJECT = Path(__file__).resolve().parent.parent

TABLES = PROJECT / "results" / "tables"
FIGURES = PROJECT / "results" / "figures"

FIGURES.mkdir(parents=True, exist_ok=True)

# STEP 2: Load previous results

candidates = pd.read_csv(
    TABLES / "early_candidate_genes.csv"
)

comparison = pd.read_csv(
    TABLES / "cross_dataset_comparison.csv"
)

gene_summary = pd.read_csv(
    TABLES / "cross_dataset_gene_summary.csv"
)

required_summary = {
    "Symbol",
    "Matched",
    "All_Probes_Supportive"
}

required_comparison = {
    "Symbol",
    "H48_Difference",
    "H63_Difference"
}

assert required_summary.issubset(gene_summary.columns)
assert required_comparison.issubset(comparison.columns)

assert gene_summary["Symbol"].is_unique

# STEP 3: Calculate summary statistics

total_candidates = candidates["Symbol"].nunique()

matched = int(gene_summary["Matched"].sum())

supportive = int(
    gene_summary["All_Probes_Supportive"].sum()
)

unmatched = total_candidates - matched
matched_without_support = matched - supportive

print("=== CROSS-DATASET SUMMARY ===")
print("Candidate genes:", total_candidates)
print("Matched genes:", matched)
print("Unmatched genes:", unmatched)
print("Directionally supported genes:", supportive)
print("Matched without support:", matched_without_support)

assert total_candidates == 469
assert matched == 409
assert supportive == 229

# STEP 4: Figure 1 — Candidate summary

labels = [
    "Discovery candidates",
    "Matched in validation dataset",
    "Directionally supported"
]

counts = [
    total_candidates,
    matched,
    supportive
]

colors = [
    "#64748B",
    "#3B82A0",
    "#26866A"
]

fig, ax = plt.subplots(figsize=(10, 5.5))

bars = ax.barh(
    labels,
    counts,
    color=colors,
    height=0.55
)

ax.invert_yaxis()

for bar, count in zip(bars, counts):
    ax.text(
        count + 6,
        bar.get_y() + bar.get_height() / 2,
        str(count),
        va="center",
        fontsize=12,
        fontweight="bold"
    )

ax.set_xlim(0, total_candidates * 1.17)

ax.set_xlabel("Number of unique gene symbols")

ax.set_title(
    "Cross-Dataset Candidate Comparison",
    fontsize=15,
    fontweight="bold",
    pad=16
)

ax.spines[["top", "right"]].set_visible(False)

ax.text(
    0.01,
    -0.2,
    (
        f"{supportive}/{matched} matched genes "
        f"({supportive/matched:.1%}) "
        "met the directional-support rule.\n"
        "Discovery: 24 h microarray; validation: "
        "day 3 RNA-seq."
    ),
    transform=ax.transAxes,
    fontsize=9,
    va="top"
)

fig.tight_layout()

summary_path = FIGURES / "cross_dataset_summary.png"

fig.savefig(
    summary_path,
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nFigure 1 saved:", summary_path)

# STEP 5: Create one record per gene for donor comparison
#
# Different microarray probes for one gene share
# the same validation-dataset donor differences.
# Check consistency before removing duplicate rows.

donor_columns = [
    "H48_Difference",
    "H63_Difference"
]

for symbol, group in comparison.groupby("Symbol"):
    for column in donor_columns:
        values = group[column].dropna().to_numpy()

        if len(values) > 1 and not np.allclose(
            values, values[0], rtol=1e-8, atol=1e-10
        ):
            raise ValueError(
                f"Inconsistent {column} for {symbol}"
            )

donor_data = (
    comparison[
        ["Symbol", "H48_Difference", "H63_Difference"]
    ]
    .drop_duplicates(subset="Symbol")
    .merge(
        gene_summary[
            ["Symbol", "Matched", "All_Probes_Supportive"]
        ],
        on="Symbol",
        how="inner"
    )
)

donor_data = donor_data[
    donor_data["Matched"]
].dropna(
    subset=["H48_Difference", "H63_Difference"]
)

print("Genes available for donor plot:", len(donor_data))

# STEP 6: Figure 2 — Validation donor agreement

support = donor_data[
    donor_data["All_Probes_Supportive"]
]

other = donor_data[
    ~donor_data["All_Probes_Supportive"]
]

fig, ax = plt.subplots(figsize=(8, 7))

ax.scatter(
    other["H48_Difference"],
    other["H63_Difference"],
    color="#9CA3AF",
    alpha=0.55,
    s=26,
    label="Other matched genes"
)

ax.scatter(
    support["H48_Difference"],
    support["H63_Difference"],
    color="#26866A",
    alpha=0.8,
    s=34,
    label="Directionally supported"
)

ax.axhline(
    0, color="black",
    linewidth=0.8,
    linestyle="--"
)

ax.axvline(
    0, color="black",
    linewidth=0.8,
    linestyle="--"
)

# Equal axes help compare the two donors visually.
values = donor_data[
    ["H48_Difference", "H63_Difference"]
].to_numpy()

bound = max(
    0.5,
    float(np.nanmax(np.abs(values))) * 1.08
)

ax.set_xlim(-bound, bound)
ax.set_ylim(-bound, bound)
ax.set_aspect("equal", adjustable="box")

ax.set_xlabel(
    "H48: AD - OS [mean log2(TPM + 1)]"
)

ax.set_ylabel(
    "H63: AD - OS [mean log2(TPM + 1)]"
)

ax.set_title(
    "Day-3 Expression-Difference Agreement\n"
    "Between Validation Donors",
    fontsize=14,
    fontweight="bold"
)

ax.legend(frameon=True)
ax.grid(alpha=0.15)

fig.tight_layout()

donor_path = FIGURES / "validation_donor_agreement.png"

fig.savefig(
    donor_path,
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Figure 2 saved:", donor_path)

# STEP 7: Final summary

print("\n=== FINAL RESULTS ===")
print("Total candidate genes:", total_candidates)
print("Matched genes:", matched)
print("Supported-direction genes:", supportive)

print("\nScript 23 completed successfully!")
