
"""
Script 22: Exploratory Cross-Dataset Comparison

Discovery: GSE80614 (microarray, 24 hours)
Validation: GSE204847 (RNA-seq TPM, day 3)

Purpose:
Compare the direction of AD-versus-OS differences
for early candidate genes across two datasets.

No formal validation significance tests.
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "results" / "tables"
RAW = ROOT / "data" / "raw"

validation_file = (
    RAW / "GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz"
)

candidate_file = TABLES / "early_candidate_genes.csv"

discovery_file = (
    TABLES / "differential_expression"
    / "AD_vs_OS_24h.csv"
)

# 1. Load datasets
validation = pd.read_csv(validation_file, sep="\t")
candidates = pd.read_csv(candidate_file)
discovery = pd.read_csv(discovery_file)

assert "gene" in validation.columns
assert validation["gene"].notna().all()
assert not validation["gene"].duplicated().any(), (
    "Duplicate gene names need review before matching"
)

# 2. Explicitly select donor/treatment replicates
groups = {
    "H48_AD": ["H48-d3-MDI-1", "H48-d3-MDI-3"],
    "H48_OS": ["H48-d3-Ost-1", "H48-d3-Ost-3"],
    "H63_AD": ["H63-d3-MDI-1", "H63-d3-MDI-3"],
    "H63_OS": ["H63-d3-Ost-1", "H63-d3-Ost-3"],
}

for columns in groups.values():
    assert all(c in validation.columns for c in columns), (
        f"Missing sample columns: {columns}"
    )

# 3. Transform TPM and average within each donor
expr = validation.set_index("gene")
expr = np.log2(expr + 1)

for name, columns in groups.items():
    expr[name] = expr[columns].mean(axis=1)

# Difference for each donor: AD minus OS
expr["H48_Difference"] = expr["H48_AD"] - expr["H48_OS"]
expr["H63_Difference"] = expr["H63_AD"] - expr["H63_OS"]

expr["Validation_Difference"] = (
    expr["H48_Difference"] + expr["H63_Difference"]
) / 2

# 4. Prepare discovery 24h contrast
assert {"Probe_ID", "Symbol", "Delta_VST"}.issubset(
    discovery.columns
)

discovery = discovery[
    discovery["Symbol"].notna()
    & discovery["Symbol"].astype(str).str.strip().ne("")
].copy()

# Keep probe-level evidence; don't silently
# average potentially discordant microarray probes.
discovery = discovery.rename(
    columns={"Delta_VST": "Discovery_Difference"}
)

candidate_symbols = set(candidates["Symbol"].dropna())

discovery = discovery[
    discovery["Symbol"].isin(candidate_symbols)
]

# 5. Combine matched gene evidence
results = discovery.merge(
    expr[
        [
            "H48_Difference",
            "H63_Difference",
            "Validation_Difference",
        ]
    ],
    left_on="Symbol",
    right_index=True,
    how="left",
)

results["Gene_Matched"] = (
    results["Validation_Difference"].notna()
)

results["Donor_Directions_Agree"] = (
    results["H48_Difference"]
    * results["H63_Difference"] > 0
)

results["Cross_Dataset_Direction_Agree"] = (
    results["Discovery_Difference"]
    * results["Validation_Difference"] > 0
)

# A conservative descriptive agreement flag
results["Supportive_Direction"] = (
    results["Gene_Matched"]
    & results["Donor_Directions_Agree"]
    & results["Cross_Dataset_Direction_Agree"]
)

# 6. Save probe-level table
output = TABLES / "cross_dataset_comparison.csv"

results.to_csv(output, index=False)

# 7. Summarise at gene level
# A gene is flagged only when all its matched
# microarray probes agree with the validation
# direction and both donor directions agree.
gene_summary = results.groupby("Symbol").agg(
    Probe_Count=("Probe_ID", "size"),
    All_Probes_Supportive=("Supportive_Direction", "all"),
    Matched=("Gene_Matched", "any"),
).reset_index()

gene_output = TABLES / "cross_dataset_gene_summary.csv"
gene_summary.to_csv(gene_output, index=False)

print("=== CROSS-DATASET COMPARISON ===")
print("Candidate gene symbols:", len(candidate_symbols))
print("Matched gene symbols:", int(gene_summary["Matched"].sum()))
print(
    "Genes with consistent directions:",
    int(gene_summary["All_Probes_Supportive"].sum())
)

print("\nFirst 15 supportive genes:")
print(
    gene_summary[
        gene_summary["All_Probes_Supportive"]
    ].head(15).to_string(index=False)
)

print("\nSaved:", output)
print("Saved:", gene_output)
print("\nScript 22 completed successfully!")
