"""Extended Data Figure 15 d-f: SAC mosaic in GCL and INL (ChAT whole-mount staining, cellpose).

i: soma density, j: soma diameter (equivalent diameter, mean per FOV), k: VDRI.
Two FOVs per retina are averaged; one point per retina.
Statistics: Mann-Whitney U, two-sided, retinas, per layer.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import plots  # noqa: E402
from common import style  # noqa: E402

LAYERS = ["GCL", "INL"]
METRICS = [
    ("ED15d", "density_cells_per_mm2", "Density (cells/mm$^2$)", (0, 1900)),
    ("ED15e", "diameter_um", "Diameter (µm)", (0, 13)),
    ("ED15f", "vdri", "VDRI", (0, 6.5)),
]


def main():
    style.setup()
    fovs = pd.read_csv(config.DATA_DIR / "sac-mosaic-fov.csv")
    retina = fovs.groupby(["retina_id", "genotype", "layer"], as_index=False).agg(
        n_fovs=("filename", "size"), **{c: (c, "mean") for _, c, _, _ in METRICS})

    fig, axes = plt.subplots(1, len(METRICS), figsize=(4.8, 1.8))
    rows = []
    for ax, (panel, col, label, ylim) in zip(axes, METRICS):
        plots.grouped_box_with_points(ax, retina, col, "layer", LAYERS)
        ax.set_ylim(*ylim)
        ax.set_ylabel(label)
        for k, layer in enumerate(LAYERS):
            row = plots.mwu_wt_vs_ko(retina[retina["layer"] == layer], col, panel, f"{col}, {layer}", "retinas")
            plots.significance(ax, row["p"], x=(k - 0.2, k + 0.2), y=ylim[1])
            ax.set_ylim(*ylim)
            rows.append(row)
        ax.set_ylim(ylim[0], ylim[1] * 1.12)
    plots.genotype_legend(axes[-1], loc="lower right")
    fig.tight_layout()

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.OUTPUT_DIR / "ed15def_sac_mosaic.pdf")
    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "ed15def_stats.csv", index=False)
    retina.to_csv(config.OUTPUT_DIR / "ed15def_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
