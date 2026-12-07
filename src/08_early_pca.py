"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 08: Early Differentiation PCA

Purpose:
Visualise early osteogenic and adipogenic differentiation
from 0 to 24 hours.

Inputs:
data/processed/expression_matrix.csv
data/processed/sample_metadata.csv

Outputs:
results/figures/early_pca_plot.png
results/tables/early_pca_coordinates.csv
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# STEP 1: File paths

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

# STEP 3: Select early samples

early_metadata = metadata_df[
    metadata_df["Time_Hours"] <= 24
].copy()

early_sample_ids = early_metadata["GSM_ID"].tolist()

early_expression = expression_df[early_sample_ids]

print("Early samples:", len(early_sample_ids))
print("Early expression matrix:", early_expression.shape)

# STEP 4: Select 2000 most variable probes

probe_variance = early_expression.var(axis=1)
top_probes = probe_variance.nlargest(2000).index

selected_expression = early_expression.loc[top_probes]

# STEP 5: Perform PCA

X = selected_expression.T.to_numpy(dtype=float)
X = X - X.mean(axis=0)

U, S, Vt = np.linalg.svd(X, full_matrices=False)

coordinates = U[:, :2] * S[:2]

explained_variance = S**2 / (len(early_sample_ids) - 1)
explained_ratio = explained_variance / explained_variance.sum()

print("PC1 variance:", round(explained_ratio[0] * 100, 2), "%")
print("PC2 variance:", round(explained_ratio[1] * 100, 2), "%")

# STEP 6: Save PCA coordinates

pca_df = early_metadata.copy()

pca_df["PC1"] = coordinates[:, 0]
pca_df["PC2"] = coordinates[:, 1]

pca_df.to_csv(
    TABLES_DIR / "early_pca_coordinates.csv",
    index=False
)

# STEP 7: Plot early PCA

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
        s=65,
        alpha=0.8
    )

plt.xlabel(f"PC1 ({explained_ratio[0] * 100:.1f}% variance)")
plt.ylabel(f"PC2 ({explained_ratio[1] * 100:.1f}% variance)")
plt.title("GSE80614: Early Differentiation PCA (0–24 Hours)")

plt.legend()
plt.grid(alpha=0.2)
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "early_pca_plot.png",
    dpi=300
)

plt.close()

print("Early PCA completed successfully!")