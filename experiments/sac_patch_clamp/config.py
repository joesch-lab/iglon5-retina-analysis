"""Paths for the SAC -> SAC patch-clamp experiment (Figure 5 e-k)."""
import os
from pathlib import Path

from common.export import FigureOutput
from common.paths import DATA_ROOT, OUTPUT_ROOT

DATA_DIR = DATA_ROOT / "sac_patch_clamp"
SOURCE_TABLES_DIR = DATA_DIR / "source_tables"
DATASET_PATH = DATA_DIR / "sac_patch_clamp.mat"

OUTPUT_DIR = FigureOutput(OUTPUT_ROOT)

# Raw .abf files are not part of the repository (see data/sac_patch_clamp/raw_abf_files.txt).
# Only build_dataset.py needs them; override with the environment variable if stored elsewhere.
RAW_ABF_DIR = Path(os.environ.get(
    "IGLON5_PATCH_ABF_DIR",
    "/path/to/Patching Data",
))
