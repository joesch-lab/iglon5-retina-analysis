"""Extended Data Figure 15 h-i: SAC varicosities near (inner 1/3) and far (outer 2/3) from the soma.

m: percentage of a cell's varicosities in each region; n: average varicosity area per cell and region.
Distance is normalised to the most distal varicosity of each cell. One point per cell.
Statistics: Mann-Whitney U, two-sided, cells, per region.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import plots  # noqa: E402
from common import style  # noqa: E402

REGIONS = ["near", "far"]
NEAR_FRACTION = 0.3333


def assign_region(varicosities):
    """As in the original analysis: near = (0, 1/3), far = (1/3, 1) of the maximum distance.

    The boundaries themselves (incl. the most distal varicosity, at exactly 1) are in neither region.
    """
    rel = varicosities["distance_from_soma_px"] / varicosities.groupby("cell_id")["distance_from_soma_px"].transform("max")
    region = np.select([(rel > 0) & (rel < NEAR_FRACTION), (rel > NEAR_FRACTION) & (rel < 1)], REGIONS, default="")
    return varicosities.assign(region=region)[region != ""]


def main():
    style.setup()
    varicosities = assign_region(pd.read_csv(config.DATA_DIR / "sac-varicosities.csv"))
    cells = varicosities.groupby(["cell_id", "genotype", "region"], as_index=False).agg(
        n_varicosities=("area_um2", "size"), mean_area_um2=("area_um2", "mean"))
    cells["percentage"] = 100 * cells["n_varicosities"] / cells.groupby("cell_id")["n_varicosities"].transform("sum")

    panels = [("ED15h", "percentage", "Percentage of varicosities", (0, 100)),
              ("ED15i", "mean_area_um2", "Average varicosity area (µm$^2$)", (2.5, 4.5))]
    fig, axes = plt.subplots(1, 2, figsize=(3.4, 1.8))
    rows = []
    for ax, (panel, col, label, ylim) in zip(axes, panels):
        plots.grouped_box_with_points(ax, cells, col, "region", REGIONS)
        ax.set_ylim(*ylim)
        ax.set_ylabel(label)
        for k, region in enumerate(REGIONS):
            sub = cells[cells["region"] == region]
            row = plots.mwu_wt_vs_ko(sub, col, panel, f"{col}, {region}", "cells")
            top = sub[col].max() + 0.04 * (ylim[1] - ylim[0])
            plots.significance(ax, row["p"], x=(k - 0.2, k + 0.2), y=top)
            ax.set_ylim(*ylim)
            rows.append(row)
        ax.set_ylim(ylim[0], ylim[1] + 0.1 * (ylim[1] - ylim[0]))
    plots.genotype_legend(axes[0], loc="upper left")
    fig.tight_layout()

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.OUTPUT_DIR / "ed15hi_sac_varicosities.pdf")
    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "ed15hi_stats.csv", index=False)
    cells.to_csv(config.OUTPUT_DIR / "ed15hi_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
