# Notebooks

Python notebooks that produce the intermediate files the morphology scripts start from. They are copies of the notebooks
that were run for the paper (outputs cleared, code unchanged); Paths are replaced with a placeholder. The raw images are not part of this repository.

| Notebook | What it does | Writes | Read by |
|---|---|---|---|
| `01_group_cellpose_sac_mosaic.ipynb` | SAC mosaic of the ChAT whole-mounts (GCL and INL, WT and KO): cell positions from the Cellpose masks (`*_seg.npy`), soma diameter, Voronoi tessellation (regularity index) and density recovery profile | `all_chat_data.pkl` | `experiments/morphology/build_dataset.py` (`IGLON5_CHAT_MOSAIC_PKL`) → `sac-mosaic-fov.csv` → Extended Data Fig. 15 d–f |
| `02_quantify_sac_varicosities.ipynb` | SAC varicosity detection on one maximum projection (adaptive threshold, morphological clean-up, connected components; contours of soma and background excluded); run once per image | a pickle per image (the notebook saves `contour_data.pkl`; the pickles of all images are collected in `wt/varicosities_data/` and `hom/varicosities_data/`) | `experiments/morphology/build_dataset.py` (`IGLON5_VARICOSITY_DIR`) → `sac-varicosities.csv` → Extended Data Fig. 15 h–i |

Requirements: Python 3.13 with `numpy`, `scipy`, `pandas`, `matplotlib`, `seaborn`, `scikit-image`, `opencv-python` and `cellpose`
(01 reads the masks saved by Cellpose; the segmentation itself was done in the Cellpose GUI, not in a notebook).

