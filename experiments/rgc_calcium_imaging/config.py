"""Paths for the RGC calcium imaging panels (Figure 4, Extended Data Figures 10-13)."""

from common.export import FigureOutput
from common.paths import DATA_ROOT, OUTPUT_ROOT

DATA_DIR = DATA_ROOT / "RGCs_calcium_imaging"
CHIRP_PATH = DATA_DIR / "rgc_chirp.mat"
DS_PATH = DATA_DIR / "rgc_direction_selectivity.mat"
RF_PATH = DATA_DIR / "rgc_receptive_fields.mat"
SPATIOTEMPORAL_PATH = DATA_DIR / "rgc_spatiotemporal_rf.mat"
FOV_MAP_PATH = DATA_DIR / "fov_retina_map.csv"

OUTPUT_DIR = FigureOutput(OUTPUT_ROOT)
