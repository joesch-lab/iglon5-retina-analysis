# SAC calcium imaging (Figure 6 b–g)

Calcium imaging of starburst amacrine cells (ChAT-IRES-Cre; AAV2-CAG.Flex.NES-jRGECO1a; *Iglon5* WT or KO).
Receptive fields from checkerboard noise (10 µm pixels), responses to the chirp stimulus (10 Hz frames).

| Panel | What | Cells | Statistics |
|---|---|---|---|
| b | Average spatial RF of ON SACs; radial RF profile per cell (grey) and mean | ON SACs, RF SNR > 15 dB: WT 166, KO 132 | — |
| c | RF centre size (gaussian-fit centre mask) | same | LMM centre ~ genotype + (1 \| FOV), REML, t-test (residual DF) |
| d | Normalised chirp responses, sorted by the response at 20–25 s | + chirp QI > 0.4: WT 54, KO 58 | — |
| e | Average normalised chirp response, mean ± SEM across retinas | + retinas with ≥ 5 cells: WT 49 cells / 5 retinas, KO 58 / 3 | — |
| f | Amplitude-modulated chirp: mean normalised response in 4 bins | same as e | rank-sum on retina means per bin, BH FDR over the 4 bins |
| g | Frequency-modulated chirp: same | same as e | same |

Panel a is a schematic with images and panel h shows example traces; they are not made here. Panels i–j (DSI vs grating
temporal frequency) use RGC data and are made in `experiments/moving_grating/`. The peak-1 panel of the earlier version
of the figure was removed, together with its code.

Script: `figures/fig6_sac_imaging.py`. Outputs go to `output/fig6/`: one PDF per panel (group), `fig6_stats.csv`
(n, group means, statistic, p, q) and source data (`fig6c_source_data.csv`, `fig6fg_source_data.csv` per cell,
`fig6fg_retina_means.csv`).

## Running

```bash
python -m venv .venv && .venv/bin/pip install -e .
.venv/bin/python experiments/sac_calcium_imaging/figures/fig6_sac_imaging.py
```

The figure script only reads `data/SACs_calcium_imaging/sac_imaging.mat`.

## Dataset (`sac_imaging.mat`)

All 360 SACs (WT 189 / 15 FOVs, KO 171 / 8 FOVs) of the grouped datasets, i.e. after Suite2p, RF estimation,
gaussian fit and ROI de-duplication (`clean_SACs_data.m`: overlapping ROIs → keep the one with the best RF SNR).
Load in Python with `scipy.io.loadmat(path, simplify_cells=True)` (or `lib/analysis.load`), in MATLAB with `load`.
`info` describes every field.

- `cells`: genotype, FOV (`rec_id`), mouse, eye, `retina_id` (mouse_eye), ROI position, ON/OFF (sign of the RF
  centre), RF SNR (dB), centre size (px).
- `maps`, same rows: spatial RF `[cell x 101 x 101]`, temporal RF `[cell x 79]`, gaussian fit parameters
  (centre and surround: amplitude, x, y, σx, σy, angle), chirp dF/F per repeat `[cell x 300 x 6]` and normalised
  median `[cell x 300]`.
- `fovs`: recordings, with `chirp_lag_frames` (see below).
- `stimulus`: chirp waveform (100 Hz) and the imaging frame rate.

## Rebuilding the dataset

`build_dataset.m` (MATLAB) reads `wt_rf_grouped_data.mat` / `ko_rf_grouped_data.mat` made by
`get_data_SACs_rf.m` (`matlab_pipeline/SACs analysis/group_and_clean_data/`) and `matlab_pipeline/chirps/chirp_waveform.mat`.

```matlab
setenv('IGLON5_SAC_DIR', '/path/to/SACs_data');
setenv('IGLON5_CHIRP_WAVEFORM', '/path/to/chirp_waveform.mat');
run('experiments/sac_calcium_imaging/build_dataset.m')
```

The figure script reproduces `compare_SAcs_RFs.m` and `compare_SAcs_chirp.m`: same cells at every selection step,
identical RF profiles, centre sizes, chirp features and p-values (float32 rounding only).


