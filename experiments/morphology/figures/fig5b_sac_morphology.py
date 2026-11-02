"""Figure 5 b: morphology of SNT-reconstructed SACs (ChAT-Cre), WT vs KO.

Number of primary branches, convex hull area, total cable length (SNT 'Cable length'); one point per cell.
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
    ("No. of primary branches", "Number of primary branches", (0, 8)),
    ("hull_area_1e4_um2", "Convex hull area (×10$^4$ µm$^2$)", (0, 11)),
    ("Cable length (µm)", "Total cable length (µm)", (0, 6500)),
]


def main():
    style.setup()
    cells = snt.load("chat-sac")
    fig, axes = plt.subplots(1, len(METRICS), figsize=(3.6, 1.8))
    rows = []
    for ax, (col, label, ylim) in zip(axes, METRICS):
        plots.box_with_points(ax, cells, col)
        ax.set_ylim(*ylim)
        ax.set_ylabel(label)
        row = plots.mwu_wt_vs_ko(cells, col, "5b", label, "cells")
        plots.significance(ax, row["p"])
        rows.append(row)
    fig.tight_layout()

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.OUTPUT_DIR / "fig5b_sac_morphology.pdf")
    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "fig5b_stats.csv", index=False)
    cells[["genotype", "cell"] + [c for c, _, _ in METRICS] + ["hull_surface_area_um2"]].to_csv(
        config.OUTPUT_DIR / "fig5b_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
