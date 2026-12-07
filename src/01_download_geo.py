import GEOparse
from pathlib import Path

GSE_ID = "GSE80614"

PROJECT_DIR = Path(__file__).resolve().parent.parent

RAW_DIR = PROJECT_DIR / "data" / "raw"

RAW_DIR.mkdir(parents=True, exist_ok=True)

print("Retrieving dataset:", GSE_ID)

gse = GEOparse.get_GEO(
    geo=GSE_ID,
    destdir=str(RAW_DIR),
    silent=False
)

print("Dataset retrieved!")

print("Number of samples:", len(gse.gsms))

print("First five sample IDs:")
for gsm_id in list(gse.gsms.keys())[:5]:
    print(gsm_id)

