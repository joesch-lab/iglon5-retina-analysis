# iglon5-retina-analysis

<!-- DRAFT: paths and data links still to be finalised before release -->

Analysis code for the *Iglon5* retina study: calcium imaging of retinal ganglion cells and starburst amacrine cells
(WT vs *Iglon5* KO), SAC → DSGC patch clamp, and morphology. The repository regenerates the figure panels, the
statistics and the source-data tables from the aggregated datasets, and contains the MATLAB code that builds those
datasets from the processed recordings.

> **Paper:** TODO (citation and DOI) · **Data:** TODO (ISTA drive DOI) · **Code release:** https://github.com/joesch-lab/iglon5-retina-analysis.

## Info
The following repository contains scripts for the morphology/physiology analysis of Iglon5 ko mutant retina and ... Bla bla bla and cite Martina repository for the rest of the code.

## Layout

```
common/            shared plotting style, paths, output routing
experiments/       one folder per experiment: build_dataset.(m|py), lib/, figures/, README.md (statistics and notes)
  rgc_calcium_imaging/  sac_calcium_imaging/  moving_grating/  gabazine/  sac_patch_clamp/  morphology/
matlab_pipeline/   MATLAB code upstream of the datasets (verbatim copies, see its README)
figures/           FIGURE_MAP.csv (every panel -> script -> output) and check_map.py
data/              aggregated datasets (not in git, see "Data")
output/            generated panels (PDF), per-panel source data and statistics (CSV), one folder per figure
run_all.py         regenerate everything and check it
```

Two layers: **MATLAB** takes the processed recordings to one aggregated dataset per experiment (`experiments/*/build_*.m`,
with the upstream code in `matlab_pipeline/`); **Python** takes the datasets to every panel, statistic and source-data table.
The `sac_patch_clamp` and `morphology` datasets are built in Python (from `.abf` files and SNT exports).

## Quick start

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e .                  # Python 3.13; add ".[raw]" only to rebuild datasets from raw files
# put the datasets in data/ (see "Data")
python run_all.py                 # all panels, then the check against figures/FIGURE_MAP.csv
python run_all.py fig4 ed13       # only the scripts whose path contains one of the words
```

Panels are written to `output/<figure>/` (`fig4/`, `ed11/`, ...): the PDF of each panel, a `*_source_data.csv` with the
plotted values and a `*_stats.csv` with the tests (test, n, statistic, p). `output/shared/` has tables that serve several
figures. `IGLON5_DATA_DIR` and `IGLON5_OUTPUT_DIR` change the data and output folders.

## Figures

| Figure | Panels generated here | Scripts (`experiments/…`) |
|---|---|---|
| Figure 4 | c, d, e, f, g, h, i, k, l+m, o, p, q, r | `rgc_calcium_imaging/chirp_clusters.py`, `rgc_calcium_imaging/fig4_direction_selectivity.py`, `morphology/fig4k_cart_jrgeco.py`, `rgc_calcium_imaging/receptive_fields.py` |
| Figure 5 | b, e, f, g, h, i, j, k | `morphology/fig5b_sac_morphology.py`, `sac_patch_clamp/fig5_ef_bmi.py`, `sac_patch_clamp/fig5_gh_ramp.py`, `sac_patch_clamp/fig5_ijk_10hz.py` |
| Figure 6 | b, c, d+e, f, g, i, j | `sac_calcium_imaging/fig6_sac_imaging.py`, `moving_grating/fig6ij_dsi_temporal_frequency.py` |
| Extended Data Fig. 10 | c, d, e, f | `rgc_calcium_imaging/chirp_clusters.py` |
| Extended Data Fig. 11 | a, b, c, d, e, f, g, h, i, j, k, l, m, n, o | `rgc_calcium_imaging/ed11_direction_selectivity.py`, `rgc_calcium_imaging/dsgc_chirp.py` |
| Extended Data Fig. 12 | a, b, c, d, e, h, i, j | `rgc_calcium_imaging/receptive_fields.py`, `morphology/ed12_hij_pcdh9_morphology.py` |
| Extended Data Fig. 13 | a, b, d, e, f, g | `rgc_calcium_imaging/receptive_fields.py`, `rgc_calcium_imaging/ed13_spatiotemporal_rf.py` |
| Extended Data Fig. 14 | a, b, c, d, e | `gabazine/ed14_gabazine.py` |
| Extended Data Fig. 15 | d, e, f, h, i | `morphology/ed15_def_sac_mosaic.py`, `morphology/ed15_hi_sac_varicosities.py` |

`figures/FIGURE_MAP.csv` lists every panel of the final figures: its content, script, output files and status (generated,
schematic or image, or not produced here); `python figures/check_map.py` verifies it against `output/`.
Not produced here: Figure 3, Extended Data Fig. 15 panels a and j–r, the example traces of Figure 6h, and the images,
schematics and example reconstructions of the other figures (marked `not_data` in the map). Notes on the statistics and on choices that differ
from the original MATLAB scripts are in `experiments/<experiment>/README.md`.

## Data

The aggregated datasets (about 250 MB; `.mat` and `.csv`) are deposited at **TODO (Zenodo DOI)** and are not stored in
git. Place them in `data/` with the same sub-folders:

```
data/RGCs_calcium_imaging/   rgc_chirp.mat  rgc_direction_selectivity.mat  rgc_receptive_fields.mat  rgc_spatiotemporal_rf.mat  fov_retina_map.csv
data/SACs_calcium_imaging/   sac_imaging.mat
data/moving_grating_dataset/ moving_grating.mat
data/gabazine_experiment/    gabazine.mat
data/sac_patch_clamp/        sac_patch_clamp.mat  source_tables/
data/morphology-data/        csv-files/
```

Every `.mat` file has an `info` field describing its content. Rebuilding a dataset needs the processed recordings, which
are not part of the deposit; the build scripts read them from the locations set at the top of each script (and the
environment variables named there), which still point to the original machine and have to be changed to rebuild.

## MATLAB pipeline

`matlab_pipeline/` holds the MATLAB scripts that were run to produce the intermediate files read by the `build_*.m` scripts:
per-recording processing, direction selectivity, chirp clustering, receptive fields, gratings, SACs and gabazine. The files
are verbatim copies from [joesch-lab/retina-analysis](https://github.com/joesch-lab/retina-analysis) and
[elequiroli/retina_analysis_Matlab](https://github.com/elequiroli/retina_analysis_Matlab) with checksums and a table that
follows each dataset back to its scripts (`PROVENANCE.csv`). Receptive-field mapping and the Gaussian fits are the method of
Gupta et al., *Nat. Neurosci.* 2023 ([doi:10.1038/s41593-023-01280-0](https://doi.org/10.1038/s41593-023-01280-0)).

## Requirements

Python 3.13 with the pinned packages in `pyproject.toml` (numpy, scipy, pandas, matplotlib, statsmodels).
MATLAB R2022b with the Image Processing, Optimization, Statistics and Machine Learning and Signal Processing toolboxes
for the dataset builders; third-party MATLAB code and further requirements are listed in `matlab_pipeline/README.md`.

## Provenance 
The analyses were developed and run by the authors in MATLAB; the scripts are in matlab_pipeline/ as they were run. The Python code in experiments/ re-implements these analyses to generate the figure panels, statistics and source data. It was written with the assistance of Claude Code (Anthropic) and reviewed by the authors. 

## License and citation

Code: MIT (`LICENSE`); the files in `matlab_pipeline/joesch-lab_retina-analysis/` keep the terms of their original repository.
Data: TODO (CC-BY-4.0 on the deposit). Please cite the paper and, for the receptive-field method, Gupta et al. 2023
(`CITATION.cff`).
