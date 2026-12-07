
"""
Script 20: Early Marker Expression Trajectories

Purpose:
Plot the baseline-adjusted mean expression of
representative probes for the first 10 candidate genes.

Inputs:
- filtered_expression_matrix.csv
- experimental_design.csv
- early_candidate_probes.csv
- early_candidate_genes.csv

Outputs:
- results/figures/early_marker_trajectories.png
- results/tables/early_marker_trajectories.csv

The figure is descriptive, not an additional
statistical significance test.
"""

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent

PROCESSED = PROJECT_DIR / "data" / "processed"
TABLES = PROJECT_DIR / "results" / "tables"
FIGURES = PROJECT_DIR / "results" / "figures"

FIGURES.mkdir(parents=True, exist_ok=True)

# STEP 1: Load data

expression = pd.read_csv(
    PROCESSED / "filtered_expression_matrix.csv",
    index_col=0
)

metadata = pd.read_csv(
    TABLES / "experimental_design.csv"
)

candidates = pd.read_csv(
    TABLES / "early_candidate_probes.csv"
)

genes = pd.read_csv(
    TABLES / "early_candidate_genes.csv"
)

times = [0, 0.5, 1, 2, 3, 6, 12, 24]

# STEP 2: Choose the first 10 ranked candidate genes

top_genes = genes.head(10)["Symbol"].tolist()

print("Selected genes:", top_genes)

# Choose one representative probe for each gene.
# Prefer earliest qualification, then lowest confirming FDR.

selected = []

for gene in top_genes:
    records = candidates[
        candidates["Symbol"] == gene
    ].sort_values(
        ["Earliest_Time_Hours", "FDR_Second", "Probe_ID"]
    )

    selected.append(records.iloc[0])

selected = pd.DataFrame(selected)

# STEP 3: Calculate mean trajectories

trajectory_records = []

for _, candidate in selected.iterrows():

    gene = candidate["Symbol"]
    probe = candidate["Probe_ID"]

    if probe not in expression.index:
        raise ValueError(f"Probe not found: {probe}")

    for lineage in ["Adipogenic", "Osteogenic"]:

        baseline_ids = metadata.loc[
            (metadata["Differentiation_Type"] == lineage)
            & (metadata["Time_Hours"] == 0),
            "GSM_ID"
        ].tolist()

        if len(baseline_ids) != 3:
            raise ValueError("Unexpected baseline replicate count")

        baseline_mean = expression.loc[
            probe, baseline_ids
        ].mean()

        for time in times:

            sample_ids = metadata.loc[
                (metadata["Differentiation_Type"] == lineage)
                & (metadata["Time_Hours"] == time),
                "GSM_ID"
            ].tolist()

            if len(sample_ids) != 3:
                raise ValueError(
                    f"Expected 3 samples: {lineage} {time}h"
                )

            mean_expression = expression.loc[
                probe, sample_ids
            ].mean()

            trajectory_records.append({
                "Symbol": gene,
                "Probe_ID": probe,
                "Lineage": lineage,
                "Time_Hours": time,
                "Mean_VST": mean_expression,
                "Baseline_Adjusted_Mean": (
                    mean_expression - baseline_mean
                )
            })

trajectories = pd.DataFrame(trajectory_records)

# STEP 4: Plot trajectories

fig, axes = plt.subplots(
    2, 5, figsize=(18, 8), sharex=True
)

axes = axes.flatten()

colors = {
    "Adipogenic": "#D97757",
    "Osteogenic": "#4878A8"
}

for ax, gene in zip(axes, top_genes):

    subset = trajectories[
        trajectories["Symbol"] == gene
    ]

    for lineage in ["Adipogenic", "Osteogenic"]:

        line = subset[
            subset["Lineage"] == lineage
        ].sort_values("Time_Hours")

        ax.plot(
            line["Time_Hours"],
            line["Baseline_Adjusted_Mean"],
            marker="o",
            markersize=4,
            linewidth=1.8,
            color=colors[lineage],
            label=lineage
        )

    ax.axhline(0, color="gray", linestyle="--",
               linewidth=0.7)

    ax.set_title(gene, fontweight="bold")
    ax.set_xticks([0, 3, 6, 12, 24])
    ax.grid(alpha=0.2)

fig.supxlabel("Time after induction (hours)")
fig.supylabel("Mean VST expression change from labelled baseline")

handles, labels = axes[0].get_legend_handles_labels()

fig.legend(
    handles, labels,
    loc="upper center",
    ncol=2,
    bbox_to_anchor=(0.5, 0.96)
)

fig.suptitle(
    "Early MSC Candidate Marker Trajectories",
    fontsize=16,
    fontweight="bold",
    y=1.01
)

fig.tight_layout(rect=[0, 0, 1, 0.92])

plot_file = FIGURES / "early_marker_trajectories.png"

fig.savefig(plot_file, dpi=300, bbox_inches="tight")
plt.close(fig)

# STEP 5: Save numerical values

table_file = TABLES / "early_marker_trajectories.csv"

trajectories.to_csv(table_file, index=False)

print("\nGenes plotted:", len(top_genes))
print("Trajectory records:", len(trajectories))
print("Figure saved:", plot_file)
print("Table saved:", table_file)

print("\nScript 20 completed successfully!")
