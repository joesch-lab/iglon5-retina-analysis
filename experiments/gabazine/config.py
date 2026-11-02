"""Paths for the gabazine experiment (Extended Data Figure 14)."""

from common.export import FigureOutput
from common.paths import DATA_ROOT, OUTPUT_ROOT

DATASET_PATH = DATA_ROOT / "gabazine_experiment" / "gabazine.mat"
OUTPUT_DIR = FigureOutput(OUTPUT_ROOT)
