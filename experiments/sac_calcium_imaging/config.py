"""Paths for the SAC calcium imaging panels (Figure 6 c-i)."""

from common.export import FigureOutput
from common.paths import DATA_ROOT, OUTPUT_ROOT

DATASET_PATH = DATA_ROOT / "SACs_calcium_imaging" / "sac_imaging.mat"
OUTPUT_DIR = FigureOutput(OUTPUT_ROOT)
