# Gabazine experiment (Extended Data Figure 14)

Thy1-jRGECO1a retinas imaged before (control) and after gabazine in the same FOV. ROIs are matched
between the two recordings with ROIMatchPub (https://github.com/ransona/ROIMatchPub). Directional selectivity is measured with moving bars,
receptive fields with checkerboard noise (10 µm pixels).

| Panel | What | Cells | Statistics |
|---|---|---|---|
| a | Example FOV (WT retina2): bar responses of DS cells grouped by control PD (k-means, k = 4); PD vectors, length = DSI | 94 DS cells | — |
| b | DSI, control vs gabazine, same cells as a | 94 DS cells, 1 retina | Wilcoxon signed-rank |
| c | PD-aligned average spatial RF; RF profile along the PD axis | 155 WT ON-OFF DS cells, 4 retinas (profiles: 148 / 151) | — |
| d | RF centre size; relative surround strength (surround / centre) | 155 cells | Wilcoxon signed-rank |
| e | ND vs PD surround strength (95th percentile of the profile on each side) | 146 cells with a profile in both recordings | Wilcoxon signed-rank, ND and PD |

- DS cell: DSI > 0.3 and DSp < 0.05 in the **control** recording.
- c–e: WT, ON-OFF in the control recording, RF SNR > 15 dB in both recordings, centre < 2000 px.
- Wilcoxon tests are two-sided and paired by cell, computed like MATLAB `signrank` (exact for n ≤ 15, otherwise
  normal approximation without continuity correction).

Script: `figures/ed14_gabazine.py`. Outputs go to `output/ed14/`: one PDF per panel, `ed14_stats.csv`
(n, means, statistic, p) and source data (`ed14ab_source_data.csv`, `ed14cde_source_data.csv`).

## Running

```bash
python -m venv .venv && .venv/bin/pip install -e .
.venv/bin/python experiments/gabazine/figures/ed14_gabazine.py
```

The figure script only reads `data/gabazine_experiment/gabazine.mat`.

## Dataset (`gabazine.mat`)

All WT ROIs matched between the control and the gabazine recording (1006 pairs, WT retinas 2–5), whether or
not they pass the selection; KO is not included. Load in Python with `scipy.io.loadmat(path, simplify_cells=True)`
(or `lib/analysis.load`), in MATLAB with `load`. `info` describes every field and the selection. ~100 MB.

- `cells`: one row per matched pair. Flags: `is_ds_control` (164), `in_panels_ab` (94 DS cells of WT retina2),
  `in_panels_cde` (155 ON-OFF DS cells, 92 of them also in a–b), `centre_ok`. Retina, ROI indices, DSI / DSp,
  PD (θ), RF SNR, ON-OFF flag, centre size (px) and surround/centre ratio for both recordings.
- `maps`, same rows as `cells`: spatial RFs (all cells; NaN if no RF), PD-aligned RFs (DS cells only), bar
  responses `[cell x direction x frame]` (119 or 120 frames per direction, NaN-padded) and response per direction.
- `fovs`: the 4 WT recordings: stamps, number of ROIs and matched pairs, camera exposure (100 ms → 10 Hz).

## Rebuilding the dataset

`build_dataset.m` (MATLAB, Image Processing and Signal Processing toolboxes) reads the per-FOV files made by
`get_data_gabazine.m` (`matlab_pipeline/gabazine_experiments/`), the `roi_match_*.mat` files and the `ds_*.mat`
files (Suite2p `iscell`, exposure time). Only WT FOVs are read; folders named `bad retinas` / `not good` are
skipped. All matched pairs are kept; the cell selection (DS, SNR, ON-OFF) is stored as flags.

```matlab
setenv('IGLON5_GABAZINE_DIR', '/path/to/gabazine experiment/after_projector_change');
run('experiments/gabazine/build_dataset.m')
```

ROI pairing, ON-OFF classification (`findpeaks` on the PD bar response), RF SNR, centre / surround masks and the PD
alignment (`imrotate`, bilinear, crop; ON centres sign-flipped) are copied from `rf_ON_OFF_DSGCs_with_gabazine.m`
and `align_and_average_matrices.m`, so the dataset reproduces the original analysis (same 155 cells; PD-aligned maps,
profiles and p-values identical up to float32 rounding).


