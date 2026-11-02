"""Repository-wide locations. Override with IGLON5_DATA_DIR / IGLON5_OUTPUT_DIR to keep data or results elsewhere."""
import os
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parents[1]

DATA_ROOT = Path(os.environ.get("IGLON5_DATA_DIR", REPO_DIR / "data"))
OUTPUT_ROOT = Path(os.environ.get("IGLON5_OUTPUT_DIR", REPO_DIR / "output"))
