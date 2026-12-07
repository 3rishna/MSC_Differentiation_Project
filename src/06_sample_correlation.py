from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# -----------------------------
# STEP 1: Define project paths
# -----------------------------
PROJECT_DIR = Path(__file__).resolve().parent.parent

EXPRESSION_FILE = PROJECT_DIR / "data" / "processed" / "expression_matrix.csv"
METADATA_FILE = PROJECT_DIR / "data" / "processed" / "sample_metadata.csv"
FIGURES_DIR = PROJECT_DIR / "results" / "figures"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# -----------------------------
# STEP 2: Load data
# -----------------------------
print("Loading data...")

expression_df = pd.read_csv(EXPRESSION_FILE, index_col=0)
metadata_df = pd.read_csv(METADATA_FILE)

print("Expression matrix shape:", expression_df.shape)
print("Metadata shape:", metadata_df.shape)

# -----------------------------
# STEP 3: Sort samples nicely
# -----------------------------
metadata_df = metadata_df.sort_values(
    by=["Differentiation_Type", "Time_Hours", "Replicate"]
).reset_index(drop=True)

sample_order = metadata_df["GSM_ID"].tolist()

# Keep only ordered sample columns
expression_df = expression_df[sample_order]

# Optional: use readable labels on the heatmap
sample_labels = metadata_df["Sample_Name"].tolist()

# -----------------------------
# STEP 4: Compute sample correlation
# -----------------------------
print("\nCalculating sample-to-sample correlation...")

correlation_matrix = expression_df.corr()

print("Correlation matrix shape:", correlation_matrix.shape)

# Rename rows/columns for readability
correlation_matrix.index = sample_labels
correlation_matrix.columns = sample_labels

# -----------------------------
# STEP 5: Save correlation matrix table
# -----------------------------
TABLES_DIR = PROJECT_DIR / "results" / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

correlation_output_file = TABLES_DIR / "sample_correlation_matrix.csv"
correlation_matrix.to_csv(correlation_output_file)

print("Correlation matrix saved:")
print(correlation_output_file)

# -----------------------------
# STEP 6: Plot heatmap
# -----------------------------
print("\nGenerating correlation heatmap...")

plt.figure(figsize=(16, 14))

sns.heatmap(
    correlation_matrix,
    cmap="coolwarm",
    square=True,
    xticklabels=True,
    yticklabels=True,
    cbar_kws={"label": "Pearson Correlation"}
)

plt.title("GSE80614 Sample-to-Sample Correlation Heatmap")
plt.xticks(rotation=90, fontsize=6)
plt.yticks(rotation=0, fontsize=6)
plt.tight_layout()

heatmap_output_file = FIGURES_DIR / "sample_correlation_heatmap.png"
plt.savefig(heatmap_output_file, dpi=300)
plt.close()

print("Heatmap saved successfully!")
print("Location:", heatmap_output_file)

print("\nScript completed successfully!")