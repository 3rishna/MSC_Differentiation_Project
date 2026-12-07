"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 09: Time-Coloured Early PCA

Purpose:
Identify temporal changes during early differentiation.

Input:
results/tables/early_pca_coordinates.csv

Output:
results/figures/early_pca_by_time.png
"""

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# STEP 1: Locate files

PROJECT_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    PROJECT_DIR / "results" / "tables"
    / "early_pca_coordinates.csv"
)

OUTPUT_FILE = (
    PROJECT_DIR / "results" / "figures"
    / "early_pca_by_time.png"
)

# STEP 2: Read existing PCA coordinates

pca_df = pd.read_csv(INPUT_FILE)

print("Samples loaded:", len(pca_df))
print("Time points:", sorted(pca_df["Time_Hours"].unique()))

assert len(pca_df) == 48, "Expected 48 early samples!"

# STEP 3: Create separate panels for each lineage

fig, axes = plt.subplots(
    1, 2,
    figsize=(15, 6),
    sharex=True,
    sharey=True
)

lineages = ["Adipogenic", "Osteogenic"]

for ax, lineage in zip(axes, lineages):

    group = pca_df[
        pca_df["Differentiation_Type"] == lineage
    ]

    scatter = ax.scatter(
        group["PC1"],
        group["PC2"],
        c=group["Time_Hours"],
        cmap="viridis",
        vmin=0,
        vmax=24,
        s=70,
        alpha=0.85,
        edgecolors="black",
        linewidths=0.3
    )

    # Label each time-point group's average position
    centers = group.groupby("Time_Hours")[["PC1", "PC2"]].mean()

    for time, point in centers.iterrows():
        ax.annotate(
            f"{time:g}h",
            (point["PC1"], point["PC2"]),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=8
        )

    ax.set_title(f"{lineage} Differentiation")
    ax.set_xlabel("PC1")
    ax.grid(alpha=0.2)

axes[0].set_ylabel("PC2")

fig.colorbar(
    scatter,
    ax=axes,
    label="Time after induction (hours)",
    shrink=0.8
)

fig.suptitle("GSE80614: Early Differentiation by Time")

fig.subplots_adjust(
    left=0.07,
    right=0.88,
    bottom=0.12,
    top=0.88,
    wspace=0.12
)

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

plt.savefig(OUTPUT_FILE, dpi=300)
plt.close()

print("Time-coloured PCA saved!")
print("Location:", OUTPUT_FILE)
print("Script 09 completed successfully!")