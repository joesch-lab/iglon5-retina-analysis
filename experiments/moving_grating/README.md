# Moving gratings at different speeds (Figure 6a)

RGCs imaged in Thy1-jRGECO1a retinas (*Iglon5* WT or KO) during gratings drifting in 12 directions at 4 speeds
(0.5, 1, 2, 4 cycles/s = 125, 250, 500, 1000 µm/s).

| Panel | What | Cells | Statistics |
|---|---|---|---|
| 6a | Mean DSI per retina vs grating speed (thin lines: retinas; thick: mean ± SEM across retinas) | DS at 250 µm/s (DSI > 0.3, shuffle p < 0.05), followed at all speeds: WT 1865 cells / 8 retinas, KO 1410 / 5 | Wilcoxon rank-sum on retina means per speed, Benjamini–Hochberg over the 4 speeds |

Script: `figures/fig6a_dsi_speed.py`. Outputs in `output/fig6/`:
- `fig6a_dsi_speed.pdf`: the panel
- `fig6a_source_data.csv`: **source data**: one row per retina × speed (mean DSI, number of DS cells and FOVs)
- `fig6a_stats.csv`: per speed: n retinas, mean and SEM per genotype, U, p, q (FDR)

## Running

```bash
python -m venv .venv && .venv/bin/pip install -e .
.venv/bin/python experiments/moving_grating/figures/fig6a_dsi_speed.py
```

## Dataset (`data/moving_grating_dataset/moving_grating.mat`)

All imaged RGCs: WT 7853 cells (16 FOVs), KO 7851 (13 FOVs). Load in Python with
`scipy.io.loadmat(path, simplify_cells=True)`, in MATLAB with `load`; `info` describes every field.

- `cells`: genotype, `fov_id`, `retina_id` (mouse_eye) and, for each speed (`0p5`, `1`, `2`, `4` cyc/s):
  `dsi_*` (DSI from raw dF/F: max response, preferred vs null direction), `dsp_*` (shuffle p-value, 500 shuffles),
  `theta_*` (preferred direction, rad), `vectsum_*`.
- `maps.mean_resp` `[cell x speed x direction]`: mean dF/F per direction (0–330°, 30° steps).
- `stimulus`: speeds in cyc/s and µm/s, spatial frequency, frame rate.

Rebuild with `build_dataset.m` (MATLAB) from `wt_/ko_grating_data_max_prefnull_dff.mat`, made by
`group_data_grating_dff.m` (`matlab_pipeline/direction_selectivity_speeds_analysis/`):

```matlab
setenv('IGLON5_GRATING_DIR', '/path/to/gratings_speed_analysis');
run('experiments/moving_grating/build_dataset.m')
```

The figure script reproduces `compare_grating_one_speed_selected.m` (Fig "per-retina DSI" and its ranksum table):
identical retina means, p and q values.

## Notes

- **Fixed cohort**: cells are classified as DS once, at 250 µm/s, and not re-selected at the other speeds. The low
  DSI at 125 µm/s therefore includes cells that are DS at 250 µm/s but not at 125 µm/s.
- **Speed in µm/s**: the stimulus has 0.01 cycles/pixel; the conversion uses 2.5 µm per projector pixel
  (250 µm period), which gives the 125–1000 µm/s on the published axis. 
- **Input version**: the figure uses `*_grating_data_max_prefnull_dff.mat`.