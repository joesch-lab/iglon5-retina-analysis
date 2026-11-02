# RGC calcium imaging (Figure 4, Extended Data Figures 10–13)

Thy1-jRGECO1a retinas, *Iglon5* WT (15 recordings, 7 retinas) and KO (24 recordings, 11 retinas).
Recording → retina assignment: `data/RGCs_calcium_imaging/fov_retina_map.csv` (written by `build_chirp_dataset.m`).

Status: **chirp, direction-selectivity and receptive-field panels done** (ED13 c was dropped; ED13 a, b, f, g and the
statistics of ED13 g and Fig 4r need the checks listed below).

## Receptive fields (binary noise, 10 µm pixels)

Cells: DSGCs (DSI > 0.3, p < 0.05) with RF SNR > 15 dB; ON-OFF or ON (manual classification). Centre size and
surround: centre < 2000 px. RF recordings: WT 9, KO 8 (FOV = recording).

| Panel | What | Cells | Statistics (original code; manuscript) |
|---|---|---|---|
| Fig 4o | PD-aligned average RF and profile along the PD axis, ON-OFF | WT 300, KO 137 (profiles 275 / 134) | — |
| Fig 4p | Centre size (mm²), ON-OFF | WT 300 / 9 FOVs, KO 136 / 8 | LMM ~ genotype + (1\|FOV), ML: p = 0.0100 (0.0099) |
| Fig 4q | Relative surround strength, ON-OFF | same | LMM: p = 0.035 (0.035) |
| Fig 4r | PD vs ND surround (95th percentile of each flank), asymmetry index inset | WT 275, KO 134 | LMM ~ genotype × direction + (1\|FOV) + (1\|cell); inset Mann–Whitney U |
| ED12 a | Example ON DSGCs (cells 6 / 24 as in the original script) | — | — |
| ED12 b | Average RF and profile, ON | WT 37, KO 28 (profiles 32 / 28) | — |
| ED12 c, d | Centre size, relative surround, ON | WT 37 / 8 FOVs, KO 28 / 7 | LMM: p = 0.023 (0.0234), p = 0.099 (0.099) |
| ED12 e | PD vs ND surround, ON | WT 32, KO 28 | LMM: all terms n.s. |
| ED13 b | Average spatiotemporal RF (RF of every latency, PD-aligned, rows 20:80) | WT 353, KO 176 DSGCs (SNR > 15) | — |
| ED13 a | Example DSGC RF and cross-section along the PD axis (cells of `receptive_fields_in_time_example.m`) | 1 WT, 1 KO | — |
| ED13 d | R² of the fit, SNR | WT 353, KO 176 (DSGCs, SNR > 15) | two-sample KS: p = 0.26, 0.56 |
| ED13 e | PD-axis profile of every cell (ON-OFF, ON) | as Fig 4r / ED12 e | — |
| ED13 f | Mean profile along the axis orthogonal to the PD (D1 below, D2 above the trough) | ON-OFF WT 243, KO 122; ON WT 28, KO 24 | — |
| ED13 g | D1 vs D2 relative surround strength (as Fig 4r) | same | LMM as Fig 4r; genotype contrast at D1 and at D2 |

Script: `figures/receptive_fields.py`; stats in `output/shared/rf_stats.csv`, source data per panel (in `output/fig4/`, `output/ed12/`, `output/ed13/`).
Dataset `data/RGCs_calcium_imaging/rgc_receptive_fields.mat` (60 MB), built by `build_rf_dataset.m` from
`all_rf_{wt,hom}.mat`: every RF ROI with recording, DSI / p, PD, ON / ON-OFF label, SNR, centre and surround size,
surround ratio, R² (centre and centre+surround, as `gaussian_fit_quality_histo.m`), gaussian parameters and temporal
RF; PD-aligned spatial RF and RF at peak variance for the analysed cells (DSGC, SNR > 15 dB).
Checked against `rf_ON_OFF_DSGCs.m`, `rf_ON_DSGCs.m`, `gaussian_fit_quality_histo.m`: identical cells, profiles,
PD / ND values and LMM results (fixed-effect SEs computed as `fitlme`: (X′V⁻¹X)⁻¹).

### PD / ND mixed model (Fig 4r, ED12 e)

| Term | ON-OFF, corrected | ON-OFF, original code | ON, corrected | ON, original |
|---|---|---|---|---|
| genotype (WT − KO, at ND) | p = 0.24 | 0.26 | 0.37 | 0.50 |
| direction (PD − ND, in KO) | p = 0.00047 | 0.00061 | 0.65 | 0.67 |
| genotype × direction | p = 0.020 | 0.023 | 0.086 | 0.099 |
| genotype (WT − KO) at PD (model refitted with PD as reference) | p = 0.010 | 0.012 | 0.042 | 0.060 |

- The original script gives WT cells IDs 1…n_WT_original and KO cells n_WT + index, so 24 ON-OFF (5 ON) pairs of WT and
  KO cells share an ID and are treated as one cell. Corrected = unique IDs; "original" reproduces the published numbers.
- **The manuscript's "LME, P = 0.0006" (Fig 4r) is the direction term within KO, not a genotype effect.** The
  genotype difference in PD/ND asymmetry is the interaction, p = 0.020 (corrected).
- **Why Fig 4r and ED13 g are annotated differently.** The model has one coefficient per comparison and none is a
  plain "WT vs KO": `genotype` is WT − KO *at the reference side only* (ND, or D1), `direction` is PD − ND *within KO
  only*, and the interaction compares the two. Fig 4r shows the direction term (***); if ED13 g shows the genotype term
  it is p = 0.19 (n.s.), so two different coefficients were annotated. WT vs KO on each side is obtained by refitting
  with that side as reference (`rf.lmm_genotype_by_side`, uncorrected for the two sides):

  | WT − KO | ND | PD | D1 | D2 |
  |---|---|---|---|---|
  | ON-OFF | p = 0.24 | p = 0.010 | p = 0.19 | p = 0.0072 |
  | ON | p = 0.37 | p = 0.042 | p = 0.18 | p = 0.27 |

  The scatter plots of Fig 4r and ED12 e are annotated with the PD − ND effect (ED13 g carries no statistics on the plot;
  its tests are only in `output/shared/rf_stats.csv`): within WT and within
  KO (model refitted with that genotype as reference, `rf.lmm_direction_by_genotype`) and the genotype × direction
  interaction (WT vs KO difference of the PD − ND difference). The per-side genotype tests above stay in
  `output/shared/rf_stats.csv`, with all other terms.

  | PD − ND (D2 − D1) | WT | KO | genotype × direction |
  |---|---|---|---|
  | Fig 4r, ON-OFF | p = 7e-19 (***) | p = 0.00047 (***) | p = 0.020 (*) |
  | ED12 e, ON | p = 0.0032 (**) | p = 0.65 (n.s.) | p = 0.086 (n.s.) |
  | ED13 g, ON-OFF | p = 0.21 (n.s.) | p = 0.020 (*) | p = 0.0089 (**) |
  | ED13 g, ON | p = 0.52 (n.s.) | p = 0.94 (n.s.) | p = 0.71 (n.s.) | Cell-level Mann–Whitney tests on each side give much smaller p (1e-4 at ND), because
  they ignore the clustering of cells within FOVs.

### ED13 a, f, g

- **ED13 f, g** are computed from the PD-aligned RFs (`rf_spatial_pd`) in the same way as the PD axis: `shifted_profiles(..., axis=2)`
  averages over columns, trough moved to the centre, same cell selection and exclusion criteria. D2 is the flank
  above the trough (rows 20–50), D1 the flank below (rows 50–80), as in the ED13 e inset. No code for this projection
  exists in the original repositories, so the definition follows the figure.
- **ED13 g statistics**: see "Why Fig 4r and ED13 g are annotated differently" above. The figure marks ED13 g as n.s.;
  WT vs KO at D1 is n.s. (p = 0.19) but at D2 p = 0.0072 (ON-OFF); genotype × direction p = 0.009 and a Mann–Whitney U
  on the asymmetry index p = 0.002. Which comparison the figure shows is to be decided.
- **ED13 a** shows the two cells of `receptive_fields_in_time_example.m`: DS cell 20 of recording 20231129-162909 (WT,
  ROI 51, ON-OFF) and DS cell 50 of recording 20240618-155159 (KO, ROI 412). The dataset classifies the KO cell as ON
  (manual label), while the panel is titled "ON-OFF DSGC". The profile is the mean over all rows of the PD-aligned RF.
- **ED13 c** (RFs with the difference-of-gaussians fit) was dropped from the figure and the code removed.

### ED13 b (spatiotemporal RF)

Script `figures/ed13_spatiotemporal_rf.py`; dataset `data/RGCs_calcium_imaging/rgc_spatiotemporal_rf.mat` (16 MB), built by
`build_rf_spatiotemporal_dataset.m` from the 17 `rfs_of_*.mat` files (1-3 GB each) with the original
`normalize_filter.m` and `align_and_average_matrices.m`, as in `get_temporalspatial_RF_together.m`. The 529 DSGCs
(SNR > 15 dB) are matched to the ROIs of each recording by order, checked against `rgc_receptive_fields.mat` (ROI counts,
SNR). `normalize_filter.m` is the one in `matlab_pipeline/RFAnalysis/`. The aligned RF
at the peak-variance latency is compared with the stored `rf_spatial_pd`, which is the average of 9 latencies around that
peak (`split_spatiotemporal.m`, saved by `RFMapping.m`): shapes agree (median correlation 0.988, 3 of 529 cells
anti-correlated through the sign of the split), amplitudes differ (about 1.2 times), so this is a sanity check and not an
exact test.

- The original script never applies its per-recording latency shift (`shift = delta_map` is the whole vector, so no
  branch of its `if` fires). The main panel is the unshifted average; `ed13b_spatiotemporal_rf_shifted.pdf` applies each
  recording's own shift (`delta_shift_*.mat`, frames).
- **Latency axis / "Delay".** The computed centre peaks at -150 ms (WT) / -200 ms (KO) latency, -50 ms after the
  per-recording shift. The published panel is labelled "Delay (ms)" with the centre near 150 ms because it was drawn
  with `matlab_pipeline/plot_spatiotemporal_RF_with_shift.m`, which moves the unshifted
  population average by `shift_ms = 300` (12 bins of 25 ms) to later lags, crops the view to -100...1600 ms and uses
  colour limits ±0.12. `ed13b_spatiotemporal_rf_delay.pdf` reproduces this (`--shift-ms 300 --crop-ms -100 1600`, the
  defaults; `--shift-ms 0` gives the computed latency axis). **This is a display offset, not a measured delay**, and the
  legend should say so. The comments of the MATLAB file say "-0.1 s to +0.1 s" / "+200 ms" but the code applies 300 ms.
  `ed13b_spatiotemporal_rf.pdf` (computed latency axis, -750...1200 ms) and `..._shifted.pdf` (per-recording shifts)
  are kept for reference.

### Still open
- **Retinas of the RF recordings**: 2 WT (20240808-153709, 20240808-174020) and 4 KO (20240618-155159,
  20241218-153204, 20241218-155959, 20250217-201535) RF recordings are not in `fov_retina_map.csv`
  (see `output/shared/rf_recordings.csv`).

## Direction selectivity (moving bar, 500 µm/s, 8 directions × 4 repeats)

DSGC = DSI > 0.3 and shuffle p < 0.05 (500 shuffles): WT 794 / 4,611 cells, KO 740 / 7,503.

| Panel | What | Cells / unit | Statistics (as in the original code) |
|---|---|---|---|
| Fig 4e, f | Example recordings (WT 20231222-162812, KO 20240618-130729): ON-OFF DSGCs with PD on the mean image; PD-aligned responses grouped by PD | WT 95, KO ON-OFF DSGCs of one recording | — |
| Fig 4g | PD in retinal coordinates (unit vectors, as `fig1_scripts.m` of the original `retina_analysis_Matlab` repository, folder `fig_scripts/`, not copied to `matlab_pipeline/`), coloured by PD group; ON-OFF DSGCs of the example recordings | WT 95, KO 69 | — |
| Fig 4h | DSI per PD group (nearest cardinal direction: nasal, dorsal, temporal, ventral) | aligned DSGCs: WT 794, KO 714 | permutation test per group (10,000 label shuffles within the group, downsampled to equal n; `fig_dsi_aligned_permutation_control.m`), Benjamini–Hochberg over the 4 groups |
| Fig 4i | Cumulative DSI distribution of all cells with p < 0.05 (no DSI threshold) | WT 1,120, KO 1,260 cells | two-sample KS (cells); inset: mean DSI per retina, Mann–Whitney U |
| Fig 4l | % DSGCs (classified ON or ON-OFF) of all cells | 7 / 11 retinas | Mann–Whitney U (exact) |
| Fig 4m | % ON-OFF and % ON of DSGCs | 7 / 11 retinas | Mann–Whitney U (exact) |
| ED11 a–f | Maps of RGCs / DSGCs, PD polar plots and histograms | aligned recordings | — |
| ED11 g | Fraction of each recording's DSGCs in each PD group | 15 / 23 recordings | Mann–Whitney U per group, uncorrected |
| ED11 h, i | DSI of ON and ON-OFF DSGCs; PD of ON DSGCs | ON 93 / 83, ON-OFF 646 / 583 cells (aligned) | Mann–Whitney U, Bonferroni ×2 (cells) |
| ED11 j, k | Example ON-OFF DSGCs (DSI 0.461 / 0.475): dF/F per repeat, PD centred; mean dF/F per direction | 1 cell each | — |
| ED11 l | Mean dF/F at PD, ±90°, ND | 794 / 740 cells | Mann–Whitney U per direction, Bonferroni ×4 (cells) |
| ED11 m | (PD−ND)/(PD+ND) vs mean response (gain, ÷ WT 95th percentile) | 794 / 740 cells, 18 retinas | LMM gain ~ DSI × genotype + (1 \| retina), ML; the *** is the DSI × genotype interaction (p = 8e-10); genotype main effect p = 0.71 |

Scripts: `figures/fig4_direction_selectivity.py`, `figures/ed11_direction_selectivity.py`. Outputs in `output/fig4/` and `output/ed11/`
(`fig4_ds_stats.csv`, `ed11_ds_stats.csv`, source data CSVs per panel).

Dataset `data/RGCs_calcium_imaging/rgc_direction_selectivity.mat` (12 MB), built by `build_ds_dataset.m` from the
precomputed grouped DSI files, the retina-aligned files (`aligned_{wt,hom}2.mat`) and the grouped bar responses:
every ROI with recording, retina, DSI, shuffle p, PD, vector sum, DS flag, manual ON / ON-OFF label, retinal position
and PD vector, PD group, normalised response and mean dF/F per direction; plus the example recordings.
Checks done by the build: the two WT DSI files are identical; aligned DSI and ON / ON-OFF labels match the DSI files.

Checked against `figure1_DSI_distribution.m` (original `retina_analysis_Matlab`, `fig_scripts/`, not copied here), `fig_DSI_boxplot_num_neurons.m`, `fig_dsi_aligned_scripts.m` and
`not_norm_polarplot.m`: identical cell sets, PD-aligned dF/F and p-values (KS with MATLAB's asymptotic formula,
exact rank-sum, LMM).

### PD groups
k-means on the PD unit vectors (k chosen by silhouette among 2–4, as `clusterDS.m`), mapped to the nearest cardinal
direction. The original was not seeded; here seed 0 is stored. Over 100 seeds the solution is k = 4 in 100/100 (WT)
and 99/100 (KO) runs and changes by at most ~3 cells; `pd_group_stability` gives the per-cell agreement.

### Notes for the legends
- **Fig 4h** uses the permutation test of `fig_dsi_aligned_permutation_control.m` ("Permutation within the directions"),
  with Benjamini–Hochberg correction over the four PD groups (groups = nearest cardinal direction). Raw p = 0.63,
  0.0006, 0.014, 0.016 (nasal, dorsal, temporal, ventral); BH-adjusted p = 0.63, 0.0024, 0.021, 0.021 = n.s., **, *, *,
  as published. With the k-means groups of Fig 4g (raw p = 0.81, 0.0004, 0.0044, 0.046; BH 0.81, 0.0016, 0.0088, 0.061)
  the stars would be n.s., **, **, n.s. The table (`fig4_ds_stats.csv`) has both the raw and the BH-adjusted p.
- **Fig 4i**: n is the cells with p < 0.05 (WT 1,120, KO 1,260), not 4,611 / 7,503 (all cells).
- **Fig 4g** plots the ON-OFF DSGCs of the example recordings (WT 20231222-162812, KO 20240618-130729) with nasal on
  the right, as ED11 b / e and the data; the published panel has N on the left.
- **ED11 a–i**: KO recording 20240509-174316 (the only recording of KO retina 2) has no retinal alignment, so the
  aligned KO data are 714 DSGCs from **10** retinas (legend: 11).
- **ED11 g** is per recording (FOV), as the legend says; the alternative version in the original script (divided by
  all cells) gives p = 0.011 / 0.007 for temporal / ventral.
- **ED11 h, l** treat cells as independent; **ED11 m** uses retina as random effect.
- **Fig 4e** example cell: `fig4e_example_traces_candidates.pdf` shows the 4 candidate cells of the original script.

## Chirp responses and functional clusters

| Panel | What | Cells | Statistics |
|---|---|---|---|
| Fig 4c | Normalised chirp responses sorted by cluster | random equal subsample, 2,298 per genotype (seeded) | — |
| Fig 4d | Fraction of each retina's clustered cells in each of the 14 clusters | QI > 0.45: WT 2,298 / 7 retinas, KO 3,443 / 11 | Mann–Whitney U per cluster on retinas (exact, as MATLAB `ranksum`), Benjamini–Hochberg over 14 clusters |
| ED10 c, e | Same heat maps, all clustered cells | WT 2,298, KO 3,443 | — |
| ED10 d, f | Mean ± SD per cluster | same | — |
| ED11 n | dF/F (mean of 6 repeats) of DSGCs, mean ± SEM across cells | QI > 0.45 **and** DS (DSI > 0.3, p < 0.05): WT 214 / 7 retinas, KO 305 / 11 | — |
| ED11 o | Peak 1 (2–4 s) and peak 2 (6–8 s) response: 95th percentile of dF/F, averaged per retina | same | Mann–Whitney U on retina means (exact) |

Scripts: `figures/chirp_clusters.py` (Fig 4c–d, ED10 c–f), `figures/dsgc_chirp.py` (ED11 n–o).
Outputs in `output/fig4/`, `output/ed10/` and `output/ed11/`: PDFs, `fig4d_source_data.csv` (proportions per retina), `fig4d_stats.csv`,
`ed10_cluster_cell_counts.csv`, `ed11o_source_data.csv` (peaks per retina), `ed11o_stats.csv`, `ed11no_cells.csv`.

Dataset `data/RGCs_calcium_imaging/rgc_chirp.mat` (27 MB): every ROI (WT 4,611, KO 7,503) with recording, retina,
chirp quality index, cluster (0 = not clustered), moving-bar DSI / p, normalised chirp and dF/F (mean of the 6
repeats), plus the chirp stimulus. Built by `build_chirp_dataset.m` (MATLAB) from the precomputed
`chirp_data_wt_hom_igLON5.mat` (made by `main_chirps_analysis_compare_ds.m`, Iglon5 configuration). The GMM
clustering was not seeded, so cluster labels are taken from that file, not recomputed.

```bash
.venv/bin/python experiments/rgc_calcium_imaging/figures/chirp_clusters.py
.venv/bin/python experiments/rgc_calcium_imaging/figures/dsgc_chirp.py
```

Checked against `figure_chirp_is_preserved.m` and `figure_chirp_DS_cells.m` (Iglon5 version, git 13140d6):
identical per-retina proportions, traces, peaks and p-values (cluster p's; peak 1 p = 0.425, peak 2 p = 0.0268).

### Notes for the legends
- **ED11 n–o cell numbers**: the plotted cells are DSGCs that also pass the chirp QI (WT 214, KO 305 cells; 7 and
  11 retinas). The submitted legend gives N = 794 / 740, which is all DSGCs regardless of chirp quality.
- **Fig 4c legend**: clustering used the QI-passing cells (WT 2,298, KO 3,443), not all cells (4,611 / 7,503).
- **Fig 4d**: no cluster differs after FDR correction; clusters 2 and 14 have uncorrected p = 0.036 and 0.027.
- **Peaks (ED11 o)**: raw 95th percentile in the window, no baseline subtraction (as in the published analysis).
- Fig 4c is a random subsample; the published one was not seeded, so rows differ slightly from the published heat map.
