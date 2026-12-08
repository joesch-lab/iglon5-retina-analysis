"""Paths for the morphology panels (Figure 4k, Figure 5b, Extended Data Figure 15 d-i, Extended Data Figure 12 h-j)."""
import os
from pathlib import Path

from common.export import FigureOutput
from common.paths import DATA_ROOT, OUTPUT_ROOT

DATA_DIR = DATA_ROOT / "morphology-data" / "csv-files"
OUTPUT_DIR = FigureOutput(OUTPUT_ROOT)

# Raw inputs are not part of the repository. Only build_dataset.py needs them;
# override with the environment variables if stored elsewhere.
MOSAIC_PKL = Path(os.environ.get(
    "IGLON5_CHAT_MOSAIC_PKL",
    "/path/to/Analysis_Chat_whole_mount/all_chat_data.pkl",
))
VARICOSITY_DIR = Path(os.environ.get(
    "IGLON5_VARICOSITY_DIR",
    "/path/to/brainbow40X/max projection",
))  # contains wt/varicosities_data/*.pkl and hom/varicosities_data/*.pkl
