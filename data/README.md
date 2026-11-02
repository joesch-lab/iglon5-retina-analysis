# data/

The aggregated datasets are **not stored in git**. Download them and place
them here with the same sub-folders (the Python scripts read them from `data/`, or from `IGLON5_DATA_DIR`):

```
data/RGCs_calcium_imaging/   rgc_chirp.mat  rgc_direction_selectivity.mat  rgc_receptive_fields.mat  rgc_spatiotemporal_rf.mat  fov_retina_map.csv
data/SACs_calcium_imaging/   sac_imaging.mat
data/moving_grating_dataset/ moving_grating.mat
data/gabazine_experiment/    gabazine.mat
data/sac_patch_clamp/        sac_patch_clamp.mat  source_tables/
data/morphology-data/        csv-files/
```

Every `.mat` file has an `info` field describing its content; the README of each experiment (`experiments/<experiment>/README.md`)
lists the fields and how the dataset is built. The raw and processed recordings used to rebuild the datasets are not part of the deposit.
