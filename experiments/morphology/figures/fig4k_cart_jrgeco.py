"""Figure 4 k: CART+ ON-OFF DSGCs among Thy1-jRGECO1a+ cells, WT vs KO.

Left: # CART+ jRGECO1a+ cells / # jRGECO1a+ cells; right: # jRGECO1a+ cells.
Counts from 4 FOVs (300 x 300 um) per retina are summed per retina; one point per retina.
Statistics: Mann-Whitney U, two-sided, retinas.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import plots  # noqa: E402
from common import style  # noqa: E402

METRICS = [
    ("cart_fraction_of_jrgeco", "# CART+ cells / # jRGECO1a+ cells", (0, 0.6)),
    ("n_jrgeco", "# jRGECO1a+ cells per retina", (0, 600)),
]


def load_fovs():
    fovs = pd.read_csv(config.DATA_DIR / "CART-quantification.csv", sep=";")
    fovs.columns = fovs.columns.str.strip()
    fovs = fovs.rename(columns={"Retina": "retina", "FOV": "fov", "NcellsCART": "n_cart",
                                "NcellsBoth": "n_both", "NcellsJRGeco": "n_jrgeco"})
    fovs["genotype"] = fovs["Type"].str.strip().str.upper()
    fovs["retina_id"] = fovs["genotype"] + "_" + fovs["retina"].astype(str)

    duplicated = fovs.duplicated(["retina_id", "fov"], keep=False)
    if duplicated.any():
        raise ValueError(f"FOV listed more than once:\n{fovs[duplicated]}")
    impossible = fovs[(fovs["n_both"] > fovs["n_cart"]) | (fovs["n_both"] > fovs["n_jrgeco"])]
    if len(impossible):
        print("WARNING: more double-labelled cells than CART+ or jRGECO1a+ cells (check the counts):")
        print(impossible[["retina_id", "fov", "n_cart", "n_both", "n_jrgeco"]].to_string(index=False), "\n")
    return fovs


def main():
    style.setup()
    fovs = load_fovs()
    retina = fovs.groupby(["retina_id", "genotype"], as_index=False).agg(
        n_fovs=("fov", "size"), n_cart=("n_cart", "sum"), n_both=("n_both", "sum"), n_jrgeco=("n_jrgeco", "sum"))
    retina["cart_fraction_of_jrgeco"] = retina["n_both"] / retina["n_jrgeco"]

    fig, axes = plt.subplots(1, len(METRICS), figsize=(2.4, 1.8))
    rows = []
    for ax, (col, label, ylim) in zip(axes, METRICS):
        plots.box_with_points(ax, retina, col)
        ax.set_ylim(*ylim)
        ax.set_ylabel(label)
        row = plots.mwu_wt_vs_ko(retina, col, "4k", col, "retinas")
        plots.significance(ax, row["p"])
        rows.append(row)
    fig.tight_layout()

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.OUTPUT_DIR / "fig4k_cart_jrgeco.pdf")
    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "fig4k_stats.csv", index=False)
    retina.to_csv(config.OUTPUT_DIR / "fig4k_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
