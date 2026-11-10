import sys
from pathlib import Path

print("Python version:", sys.version)
print("Project directory:", Path.cwd())
print("Virtual environment:", sys.executable)

print("Raw data folder exists:", Path("data/raw").exists())
print("Processed data folder exists:", Path("data/processed").exists())