# Moving gratings at different temporal frequencies (Figure 6 i–j)

RGCs imaged in Thy1-jRGECO1a retinas (*Iglon5* WT or KO) during square-wave gratings drifting in 12 directions at 4
temporal frequencies with a constant spatial frequency (0.12 cycles/°, 250 µm period): 0.5, 1, 2, 4 Hz
(= 125, 250, 500, 1000 µm/s).

| Panel | What | Cells | Statistics |
|---|---|---|---|
| 6i | Mean DSI per retina vs temporal frequency (thin lines: retinas; thick: mean ± SEM across retinas) | DS at 1 Hz (DSI > 0.3, shuffle p < 0.05), followed at all frequencies: WT 1865 cells / 8 retinas, KO 1410 / 5 | exact permutation test on retina means per frequency (all 1287 splits of the 13 retinas), Benjamini–Hochberg over the 4 frequencies → stars |
| 6j | ΔDSI (WT − KO) per frequency: hierarchical bootstrap distribution (half violin), 95 % percentile CI (line), observed difference of the retina means (dot) | same | bootstrap: retinas, then cells within each retina, resampled with replacement (10 000 resamples); stars as in i |

Script: `figures/fig6ij_dsi_temporal_frequency.py`, a port of `final_grating_one_speed_selected.m`
(`matlab_pipeline/direction_selectivity_speeds_analysis/`). Outputs in `output/fig6/`:
- `fig6i_dsi_frequency.pdf`, `fig6j_delta_dsi.pdf`: the panels
- `fig6ij_source_data.csv`: **source data**: one row per retina × frequency (mean DSI, number of DS cells and FOVs)
- `fig6j_bootstrap.csv`: **source data** of the violins: the 10 000 bootstrap ΔDSI per frequency
- `fig6ij_stats.csv`: per frequency: n, mean and SEM per genotype, ΔDSI with 95 % CI and bootstrap p, permutation
  p and q (stars), rank-sum p and q, Cohen's d on retina means; last row: retina-level linear mixed model
  `DSI ~ genotype * frequency + (1 | retina)` (REML, sum coding), Wald χ² of the genotype × frequency interaction

## Running

```bash
python -m venv .venv && .venv/bin/pip install -e .
.venv/bin/python experiments/moving_grating/figures/fig6ij_dsi_temporal_frequency.py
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

The figure script reproduces `final_grating_one_speed_selected.m`: identical cohort, retina means and SEM, and
identical permutation p and q values (the test is exact). The rank-sum p and q values in the stats file are those of
the previous version of the panel (`compare_grating_one_speed_selected.m`).

## Notes

- **Fixed cohort**: cells are classified as DS once, at 1 Hz (250 µm/s), and not re-selected at the other
  frequencies. The low DSI at 0.5 Hz therefore includes cells that are DS at 1 Hz but not at 0.5 Hz.
- **Temporal frequency and speed**: the stimulus has 0.01 cycles/pixel and 2.5 µm per projector pixel (250 µm period),
  so 1 Hz = 250 µm/s. The dataset keeps the speed tags in cycles/s (`dsi_0p5` … `dsi_4`), which equal Hz.
- **Bootstrap**: numpy's random generator is not MATLAB's `rng(1)`, so the bootstrap CI and p values differ from the
  MATLAB output in the third decimal. The observed ΔDSI and the stars do not depend on the bootstrap.
- **Mixed model**: statsmodels has no Satterthwaite degrees of freedom; the interaction is tested with a Wald χ²
  instead of MATLAB's F test (`anova(..., 'DFMethod', 'satterthwaite')`), so the p value can differ. The cell-level
  mixed model per frequency and the slope-per-doubling model of the MATLAB script (its sections 3 and 5) are not ported:
  they are supporting analyses not used in the figure.
- **Shuffles**: the DSI p-value of the gratings comes from 500 direction shuffles (`computeDSI_raw`); the Methods
  give 1000 permutations for the DS test.
- **Input version**: the figure uses `*_grating_data_max_prefnull_dff.mat`.
- **Panel h** (example PD/ND traces) is not made here: the dataset holds the mean response per direction, not the
  time traces. It was made with `plot_grating_example_representative.m` from the per-recording data.
