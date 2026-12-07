
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614
Script 15: Baseline Comparison

Purpose:
Compare the expression profiles of the six
undifferentiated baseline samples.

Inputs:
data/processed/filtered_expression_matrix.csv
data/processed/sample_metadata.csv

Outputs:
results/figures/baseline_comparison.png
results/tables/baseline_summary.csv
"""

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# STEP 1: Define paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

EXPRESSION_FILE = (
    PROJECT_DIR / "data/processed/filtered_expression_matrix.csv"
)

METADATA_FILE = (
    PROJECT_DIR / "data/processed/sample_metadata.csv"
)

FIGURES_DIR = PROJECT_DIR / "results/figures"
TABLES_DIR = PROJECT_DIR / "results/tables"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)
TABLES_DIR.mkdir(parents=True, exist_ok=True)

# STEP 2: Load data

print("Loading datasets...")

expression_df = pd.read_csv(EXPRESSION_FILE, index_col=0)
metadata_df = pd.read_csv(METADATA_FILE)

# STEP 3: Identify baseline samples

baseline = metadata_df[
    metadata_df["Time_Hours"] == 0
]

ad_ids = baseline[
    baseline["Differentiation_Type"] == "Adipogenic"
]["GSM_ID"].tolist()

os_ids = baseline[
    baseline["Differentiation_Type"] == "Osteogenic"
]["GSM_ID"].tolist()

assert len(ad_ids) == 3
assert len(os_ids) == 3

print("\nAdipogenic-labelled baseline:", ad_ids)
print("Osteogenic-labelled baseline:", os_ids)

# STEP 4: Calculate average expression per probe

ad_mean = expression_df[ad_ids].mean(axis=1)
os_mean = expression_df[os_ids].mean(axis=1)

baseline_summary = pd.DataFrame({
    "Probe_ID": expression_df.index,
    "AD_Baseline_Mean": ad_mean.values,
    "OS_Baseline_Mean": os_mean.values
})

baseline_summary["Mean_Difference"] = (
    baseline_summary["AD_Baseline_Mean"]
    - baseline_summary["OS_Baseline_Mean"]
)

# STEP 5: Calculate correlation

correlation = ad_mean.corr(os_mean)

print("\nBaseline mean-expression correlation:", round(correlation, 4))

print(
    "Median absolute baseline difference:",
    round(baseline_summary["Mean_Difference"].abs().median(), 4)
)

# STEP 6: Generate comparison plot

plt.figure(figsize=(8, 7))

plt.scatter(
    ad_mean,
    os_mean,
    s=5,
    alpha=0.25
)

limits = [
    min(ad_mean.min(), os_mean.min()),
    max(ad_mean.max(), os_mean.max())
]

plt.plot(limits, limits, linestyle="--", color="red")

plt.xlabel("AD-labelled baseline: Mean expression")
plt.ylabel("OS-labelled baseline: Mean expression")

plt.title("GSE80614: Comparison of Baseline Groups")
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "baseline_comparison.png",
    dpi=300
)

plt.close()

# STEP 7: Save summary

baseline_summary.to_csv(
    TABLES_DIR / "baseline_summary.csv",
    index=False
)

print("\nBaseline comparison completed successfully!")
