"""Extended Data Figure 12 h-j: morphology of SNT-reconstructed Pcdh9-Cre ON DSGCs, WT vs KO.

h: average branch length, i: number of branch points, j: convex hull area; one point per cell.
Statistics: Mann-Whitney U, two-sided, cells.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import plots, snt  # noqa: E402
from common import style  # noqa: E402

METRICS = [
    ("ED12h", "Average branch length (µm)", "Average branch length (µm)", (20, 45)),
    ("ED12i", "No. of branch points", "Number of branch points", (20, 130)),
    ("ED12j", "hull_area_1e4_um2", "Convex hull area (×10$^4$ µm$^2$)", (10, 25)),
]


def main():
    style.setup()
    cells = snt.load("pcdh9")
    fig, axes = plt.subplots(1, len(METRICS), figsize=(3.6, 1.8))
    rows = []
    for ax, (panel, col, label, ylim) in zip(axes, METRICS):
        plots.box_with_points(ax, cells, col)
        ax.set_ylim(*ylim)
        ax.set_ylabel(label)
        row = plots.mwu_wt_vs_ko(cells, col, panel, col, "cells")
        plots.significance(ax, row["p"])
        rows.append(row)
    fig.tight_layout()

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.OUTPUT_DIR / "ed12hij_pcdh9_morphology.pdf")
    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "ed12hij_stats.csv", index=False)
    cells[["genotype", "cell"] + [c for _, c, _, _ in METRICS] + ["hull_surface_area_um2"]].to_csv(
        config.OUTPUT_DIR / "ed12hij_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
