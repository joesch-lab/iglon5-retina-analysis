"""SNT reconstruction measurements: bulk measurements + convex hull, one row per cell."""
import pandas as pd

import config

FILE_GENOTYPE = {"wild-type": "WT", "knockout": "KO"}


def load(prefix):
    """prefix: 'chat-sac' or 'pcdh9'."""
    tables = []
    for name, genotype in FILE_GENOTYPE.items():
        bulk = pd.read_csv(config.DATA_DIR / f"{prefix}-{name}-bulk-measurements.csv")
        hull = pd.read_csv(config.DATA_DIR / f"{prefix}-{name}-convex-hull.csv")
        # 3D convex hull: 'Size' is the volume (um^3), 'Boundary Size' the surface area (um^2).
        # The figures use 'Boundary Size' as "convex hull area".
        hull = hull[["cell", "Size", "Boundary Size"]].rename(
            columns={"Size": "hull_volume_um3", "Boundary Size": "hull_surface_area_um2"})
        t = bulk.merge(hull, on="cell", validate="one_to_one")
        t.insert(0, "genotype", genotype)
        tables.append(t)
    out = pd.concat(tables, ignore_index=True)
    out["hull_area_1e4_um2"] = out["hull_surface_area_um2"] / 1e4
    return out
