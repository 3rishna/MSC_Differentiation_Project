
"""
Project: MSC Differentiation Analysis
Dataset: GSE80614

Script 14: Probe-to-Gene Annotation

Purpose:
Map retained microarray probe IDs to the
GPL6947 platform's gene annotations.

Inputs:
data/raw/GSE80614_family.soft.gz
data/processed/filtered_expression_matrix.csv

Output:
data/processed/probe_annotation.csv
"""

from pathlib import Path
import GEOparse
import pandas as pd

# STEP 1: Define file paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

SOFT_FILE = (
    PROJECT_DIR / "data" / "raw"
    / "GSE80614_family.soft.gz"
)

EXPRESSION_FILE = (
    PROJECT_DIR / "data" / "processed"
    / "filtered_expression_matrix.csv"
)

OUTPUT_FILE = (
    PROJECT_DIR / "data" / "processed"
    / "probe_annotation.csv"
)

# STEP 2: Load the expression matrix

print("Loading filtered expression matrix...")

expression_df = pd.read_csv(
    EXPRESSION_FILE,
    index_col=0
)

print("Filtered expression shape:", expression_df.shape)

# STEP 3: Read platform annotations

print("\nLoading platform annotations...")

gse = GEOparse.get_GEO(
    filepath=str(SOFT_FILE),
    silent=True
)

platform_df = gse.gpls["GPL6947"].table.copy()

print("Platform annotation shape:", platform_df.shape)

# STEP 4: Select relevant annotation columns

annotation_columns = [
    "ID",
    "Symbol",
    "Entrez_Gene_ID",
    "RefSeq_ID",
    "ILMN_Gene"
]

annotation_df = platform_df[
    annotation_columns
].copy()

annotation_df = annotation_df.rename(
    columns={"ID": "Probe_ID"}
)

# Verify that each platform probe has one annotation row

assert annotation_df["Probe_ID"].is_unique, (
    "Duplicate probe IDs in platform annotation!"
)

# STEP 5: Match retained probes to annotations

print("\nMatching probes to gene annotations...")

retained_probes = pd.DataFrame({
    "Probe_ID": expression_df.index
})

annotated_df = retained_probes.merge(
    annotation_df,
    on="Probe_ID",
    how="left",
    validate="one_to_one",
    indicator=True
)

# STEP 6: Check annotation completeness

matched = (
    annotated_df["_merge"] == "both"
).sum()

unmatched = (
    annotated_df["_merge"] == "left_only"
).sum()

# Empty gene symbols should count as missing

annotated_df["Symbol"] = (
    annotated_df["Symbol"]
    .astype("string")
    .str.strip()
    .replace("", pd.NA)
)

missing_symbols = annotated_df["Symbol"].isna().sum()

annotated_genes = annotated_df["Symbol"].nunique()

print("\n=== ANNOTATION SUMMARY ===")

print("Retained probes:", len(retained_probes))
print("Matched to platform:", matched)
print("Unmatched probes:", unmatched)
print("Probes without gene symbols:", missing_symbols)
print("Unique nonmissing gene symbols:", annotated_genes)

# STEP 7: Validate retained probe count

assert len(annotated_df) == len(expression_df), (
    "Probe count changed during annotation!"
)

assert annotated_df["Probe_ID"].is_unique, (
    "Duplicate probe IDs after annotation!"
)

# STEP 8: Save results

annotated_df = annotated_df.drop(
    columns=["_merge"]
)

OUTPUT_FILE.parent.mkdir(
    parents=True,
    exist_ok=True
)

annotated_df.to_csv(
    OUTPUT_FILE,
    index=False
)

print("\nAnnotation file saved!")
print("Location:", OUTPUT_FILE)

print("\nFirst five annotated probes:")
print(annotated_df.head())

print("\nScript 14 completed successfully!")
