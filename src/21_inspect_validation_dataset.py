
"""
Script 21 — Inspect independent validation dataset

Dataset: GSE204847
Source: NCBI GEO
Purpose: Download and inspect processed RNA-seq TPM data.

No differential-expression tests are performed.
"""

from pathlib import Path
from urllib.request import urlretrieve
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
RAW = PROJECT / "data" / "raw"
TABLES = PROJECT / "results" / "tables"

RAW.mkdir(parents=True, exist_ok=True)
TABLES.mkdir(parents=True, exist_ok=True)

filename = "GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz"

url = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/"
    "GSE204nnn/GSE204847/suppl/" + filename
)

file_path = RAW / filename

# STEP 1 — Download file
if not file_path.exists():
    print("Downloading GSE204847...")
    urlretrieve(url, file_path)
else:
    print("Dataset already downloaded.")

print("File size (bytes):", file_path.stat().st_size)

# STEP 2 — Read compressed TSV
print("\nReading expression table...")

df = pd.read_csv(
    file_path,
    sep="\t",
    compression="gzip",
    low_memory=False
)

# STEP 3 — Inspect structure
print("\n=== DATASET STRUCTURE ===")
print("Rows:", df.shape[0])
print("Columns:", df.shape[1])

print("\nFirst 15 column names:")
for column in df.columns[:15]:
    print(column)

print("\nFirst 5 records:")
print(df.iloc[:5, :6].to_string(index=False))

print("\nMissing values:", int(df.isna().sum().sum()))

print("\nColumn data types:")
print(df.dtypes.value_counts())

# STEP 4 — Save a preview
preview = TABLES / "validation_dataset_preview.csv"
df.iloc[:20, :15].to_csv(preview, index=False)

print("\nPreview saved:", preview)
print("\nScript 21 completed successfully!")
