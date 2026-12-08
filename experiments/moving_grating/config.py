"""Paths for the moving grating panel (Figure 6 i-j)."""

from common.export import FigureOutput
from common.paths import DATA_ROOT, OUTPUT_ROOT

DATASET_PATH = DATA_ROOT / "moving_grating_dataset" / "moving_grating.mat"
OUTPUT_DIR = FigureOutput(OUTPUT_ROOT)
