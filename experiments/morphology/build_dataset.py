"""Export the SAC mosaic and varicosity measurements from the original pickles to CSV.

Writes to data/morphology-data/csv-files/:
  sac-mosaic-fov.csv     one row per field of view (Extended Data Fig 15 d-f)
  sac-varicosities.csv   one row per detected varicosity (Extended Data Fig 15 h-i)

The other CSVs in that folder (SNT reconstructions, CART counts) are used as they are.
"""
import pickle
import re

import cv2
import numpy as np
import pandas as pd

import config

GENOTYPE = {"wt": "WT", "hom": "KO"}
LAYER = {"GCL": "GCL", "IPL": "INL"}  # the pickle calls the INL imaging plane "IPL"

PIXEL_PER_UM = 5.9007         # 40X images
MAX_MEAN_INTENSITY = 75       # contours brighter than this are soma/background, not varicosities


def fov_metadata(fname):
    """Animal, retina and date from the file name, as in the original analysis.

    Two FOVs were imaged per retina; FOVs with the same (date, animal, retina) are one retina.
    """
    retina = re.search(r"(retina|reti)(\d)", fname, re.IGNORECASE)
    animal = re.search(r"(animal|anim|hom)(\d)", fname, re.IGNORECASE)
    date = (re.search(r"\d{2}_\d{2}_\d{4}", fname) or re.search(r"\d{2}_\d{2}_\d{2}", fname)
            or re.search(r"C\d-\d{6}", fname))
    return {
        "date": date.group(0) if date else "unknown",
        "animal": animal.group(0).lower() if animal else "animal1",
        "retina": f"retina{retina.group(2)}" if retina else "unknown",
    }


def build_mosaic():
    with open(config.MOSAIC_PKL, "rb") as f:
        data = pickle.load(f)
    rows = []
    for key, fovs in data.items():
        group, layer = key.split("_")
        for fov in fovs:
            meta = fov_metadata(fov["filename"])
            rows.append({
                "filename": fov["filename"],
                "genotype": GENOTYPE[group],
                "layer": LAYER[layer],
                **meta,
                "retina_id": f"{GENOTYPE[group]}_{meta['date']}_{meta['animal']}_{meta['retina']}",
                "n_cells": len(fov["diameter_eq"]),
                "density_cells_per_mm2": fov["density"],
                "diameter_um": np.mean(fov["diameter_eq"]),
                "vdri": fov["vdri"],
            })
    return pd.DataFrame(rows)


def contour_intensities(d):
    """Mean intensity inside each varicosity contour, as computed in the original analysis.

    The original measured the blue channel of the image *after* drawing all contour outlines
    (green) and the soma contour (red) on it, so outline pixels count as 0. This lowers the mean
    of small contours and the threshold mainly removes large bright blobs. Kept as is so the
    curated set matches the published panels.
    """
    image = d["image"].copy()
    cv2.drawContours(image, d["valid_contours_sel"], -1, color=0, thickness=1)
    cv2.drawContours(image, d["soma_contour"], -1, color=0, thickness=1)
    out = []
    for contour in d["valid_contours_sel"]:
        mask = np.zeros(image.shape, dtype=np.uint8)
        cv2.drawContours(mask, [contour], -1, color=255, thickness=-1)
        out.append(image[mask == 255].mean())
    return out


def build_varicosities():
    rows = []
    for group in GENOTYPE:
        for path in sorted((config.VARICOSITY_DIR / group / "varicosities_data").glob("*.pkl")):
            with open(path, "rb") as f:
                d = pickle.load(f)
            n_kept = 0
            for intensity, area_px, dist_px in zip(contour_intensities(d), d["varicosity_sizes_sel"],
                                                   d["dist_from_soma_sel"]):
                if intensity > MAX_MEAN_INTENSITY:
                    continue
                n_kept += 1
                rows.append({
                    "cell_id": path.stem.removeprefix("varicosities_"),
                    "genotype": GENOTYPE[group],
                    "area_um2": area_px / PIXEL_PER_UM ** 2,
                    "distance_from_soma_px": dist_px,
                })
            print(f"{GENOTYPE[group]}  {path.name}: {n_kept} / {len(d['valid_contours_sel'])} varicosities kept")
    return pd.DataFrame(rows)


def main():
    mosaic = build_mosaic()
    mosaic.to_csv(config.DATA_DIR / "sac-mosaic-fov.csv", index=False)
    print(mosaic.groupby(["layer", "genotype"]).agg(fovs=("filename", "size"), retinas=("retina_id", "nunique")))

    varicosities = build_varicosities()
    varicosities.to_csv(config.DATA_DIR / "sac-varicosities.csv", index=False)
    print(varicosities.groupby("genotype").agg(cells=("cell_id", "nunique"), varicosities=("cell_id", "size")))


if __name__ == "__main__":
    main()
