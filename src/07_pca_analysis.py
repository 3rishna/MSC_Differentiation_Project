"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 07: Principal Component Analysis

Purpose:
Visualise sample relationships and detect potential outliers.

Inputs:
data/processed/expression_matrix.csv
data/processed/sample_metadata.csv

Outputs:
results/figures/pca_plot.png
results/tables/pca_coordinates.csv
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# STEP 1: Locate files

PROJECT_DIR = Path(__file__).resolve().parent.parent

EXPRESSION_FILE = PROJECT_DIR / "data/processed/expression_matrix.csv"
METADATA_FILE = PROJECT_DIR / "data/processed/sample_metadata.csv"

FIGURES_DIR = PROJECT_DIR / "results/figures"
TABLES_DIR = PROJECT_DIR / "results/tables"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)
TABLES_DIR.mkdir(parents=True, exist_ok=True)

# STEP 2: Load data

print("Loading data...")

expression_df = pd.read_csv(EXPRESSION_FILE, index_col=0)
metadata_df = pd.read_csv(METADATA_FILE)

sample_ids = metadata_df["GSM_ID"].tolist()

assert set(sample_ids) == set(expression_df.columns)
assert not expression_df.isna().any().any()

expression_df = expression_df[sample_ids]

print("Expression matrix:", expression_df.shape)

# STEP 3: Select the 2000 most variable probes

probe_variance = expression_df.var(axis=1)

top_probes = probe_variance.nlargest(2000).index

selected_df = expression_df.loc[top_probes]

print("Selected variable probes:", len(top_probes))

# STEP 4: Prepare data for PCA

# PCA expects samples as rows and probes as columns.
X = selected_df.T.to_numpy(dtype=float)

# Centre each probe across samples.
X = X - X.mean(axis=0)

# STEP 5: Perform PCA using singular value decomposition

print("Performing PCA...")

U, S, Vt = np.linalg.svd(X, full_matrices=False)

coordinates = U[:, :2] * S[:2]

explained_variance = S**2 / (len(sample_ids) - 1)
explained_ratio = explained_variance / explained_variance.sum()

print("PC1 variance explained:", round(explained_ratio[0] * 100, 2), "%")
print("PC2 variance explained:", round(explained_ratio[1] * 100, 2), "%")

# STEP 6: Save PCA coordinates

pca_df = metadata_df.copy()

pca_df["PC1"] = coordinates[:, 0]
pca_df["PC2"] = coordinates[:, 1]

pca_df.to_csv(
    TABLES_DIR / "pca_coordinates.csv",
    index=False
)

# STEP 7: Generate PCA scatter plot

plt.figure(figsize=(10, 8))

colors = {
    "Adipogenic": "orange",
    "Osteogenic": "royalblue"
}

for lineage, group in pca_df.groupby("Differentiation_Type"):

    plt.scatter(
        group["PC1"],
        group["PC2"],
        color=colors[lineage],
        label=lineage,
        alpha=0.8,
        s=65
    )

# Label the day-13 samples for identification.
for _, sample in pca_df[pca_df["Time_Hours"] == 312].iterrows():
    plt.annotate(
        sample["Sample_Name"],
        (sample["PC1"], sample["PC2"]),
        fontsize=8,
        xytext=(5, 5),
        textcoords="offset points"
    )

plt.xlabel(f"PC1 ({explained_ratio[0] * 100:.1f}% variance)")
plt.ylabel(f"PC2 ({explained_ratio[1] * 100:.1f}% variance)")

plt.title("GSE80614: PCA of 2000 Most Variable Probes")
plt.legend()
plt.grid(alpha=0.2)
plt.tight_layout()

plt.savefig(FIGURES_DIR / "pca_plot.png", dpi=300)
plt.close()

print("PCA plot saved successfully!")
print("Script 07 completed!")