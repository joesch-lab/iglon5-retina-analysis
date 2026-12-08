# Morphology (Figure 4k, Figure 5b, Extended Data Figure 15 d–i, Extended Data Figure 12 h–j)

| Panel | What | Script | Data (`data/morphology-data/csv-files/`) | Unit / statistics |
|---|---|---|---|---|
| 4k | CART+ cells / jRGECO1a+ cells; # jRGECO1a+ cells | `figures/fig4k_cart_jrgeco.py` | `CART-quantification.csv` | retina (4 FOVs summed); Mann–Whitney U |
| 5b | SAC primary branches, convex hull area, total cable length (SNT `Cable length`) | `figures/fig5b_sac_morphology.py` | `chat-sac-*-bulk-measurements.csv`, `chat-sac-*-convex-hull.csv` | cell; Mann–Whitney U |
| ED15 d–f | SAC density, soma diameter, VDRI in GCL and INL | `figures/ed15_def_sac_mosaic.py` | `sac-mosaic-fov.csv` | retina (2 FOVs averaged); Mann–Whitney U per layer |
| ED15 h–i | % varicosities and average varicosity area, near vs far from soma | `figures/ed15_hi_sac_varicosities.py` | `sac-varicosities.csv` | cell; Mann–Whitney U per region |
| ED12 h–j | Pcdh9 ON DSGC average branch length, branch points, convex hull area | `figures/ed12_hij_pcdh9_morphology.py` | `pcdh9-*-bulk-measurements.csv`, `pcdh9-*-convex-hull.csv` | cell; Mann–Whitney U |

Figure 5a and Extended Data Figure 12 f–g are images/reconstructions and are not generated here.
All tests are two-sided. Outputs go to the folder of the figure they belong to (`output/fig4/`, `output/fig5/`, `output/ed15/`, `output/ed12/`): one PDF per figure group, plus a
`*_stats.csv` (test, n, medians, statistic, p) and a `*_source_data.csv` with the values plotted.

## Running

```bash
python -m venv .venv && .venv/bin/pip install -e .
.venv/bin/python experiments/morphology/figures/fig4k_cart_jrgeco.py
.venv/bin/python experiments/morphology/figures/fig5b_sac_morphology.py
.venv/bin/python experiments/morphology/figures/ed15_def_sac_mosaic.py
.venv/bin/python experiments/morphology/figures/ed15_hi_sac_varicosities.py
.venv/bin/python experiments/morphology/figures/ed12_hij_pcdh9_morphology.py
```

The figure scripts only read the CSVs in `data/morphology-data/csv-files/`.

## Rebuilding the SAC mosaic and varicosity tables

`sac-mosaic-fov.csv` and `sac-varicosities.csv` are exported from the original analysis pickles
(not included in this repository):

Needs the raw-data extras (`.venv/bin/pip install -e ".[raw]"`):

```bash
IGLON5_CHAT_MOSAIC_PKL="/path/to/all_chat_data.pkl" \
IGLON5_VARICOSITY_DIR="/path/to/brainbow40X/max projection" \
.venv/bin/python experiments/morphology/build_dataset.py
```

- `all_chat_data.pkl`: cellpose segmentation of ChAT whole-mount stainings, one entry per FOV.
- `max projection/{wt,hom}/varicosities_data/*.pkl`: curated varicosity detections of single SACs (40X).

## Analysis notes

- **Convex hull area** is SNT's 3D convex hull `Boundary Size`, i.e. the hull's *surface area*
  (`Size` is its volume). Both are kept in the source data.

- **SAC mosaic**: FOVs with the same date, animal and retina in the file name are one retina
  (parsed as in the original analysis). The pickle labels the INL imaging plane `IPL`; it is called INL here.
  Diameter is the mean equivalent diameter of the segmented somata in a FOV.
- **Varicosities**: area in µm² (5.9007 px/µm). Contours with mean intensity > 75 are discarded. As in the
  original analysis, the intensity is measured after all contour outlines are drawn on the image (outline
  pixels count as 0), so the threshold mainly removes large bright blobs. Distance is normalised per cell
  to the most distal varicosity; near = (0, 1/3), far = (1/3, 1).
- **CART**: the per-retina ratio is Σ double-labelled / Σ jRGECO1a+ over the 4 FOVs. The script stops if a
  FOV is listed twice, and warns when a FOV has more double-labelled than CART+ or jRGECO1a+ cells.
