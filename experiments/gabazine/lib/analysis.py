"""RF profiles and statistics for the gabazine experiment.

Cell selection is done in build_dataset.m (flags in_panels_ab / in_panels_cde / centre_ok).
Ported from retina_analysis_Matlab (rf_ON_OFF_DSGCs_with_gabazine.m, test_example_rf.m).
MATLAB indices in comments are 1-based; the code is 0-based.
"""
import numpy as np
import pandas as pd
import scipy.io
from scipy.stats import wilcoxon

DSI_THR = 0.3              # only drawn as a reference line (panel b); selection is in build_dataset.m
PIXEL_UM = 10
TROUGH_IDX = 49            # MATLAB 50: the profile trough is shifted here
ND_RANGE = slice(19, 50)   # MATLAB 20:50
PD_RANGE = slice(49, 80)   # MATLAB 50:80


def load(path):
    """cells: one row per plotted cell; maps: arrays whose first axis is the same rows."""
    d = scipy.io.loadmat(path, simplify_cells=True)
    cells = pd.DataFrame(d["cells"])
    for col in ["in_panels_ab", "in_panels_cde", "centre_ok", "is_onoff_control"]:
        cells[col] = cells[col].astype(bool)
    fovs = pd.DataFrame(d["fovs"])
    return cells, d["maps"], fovs, np.asarray(d["bar_angles"], dtype=float)


def shifted_profiles(aligned, surround_cap):
    """PD-axis RF profile per cell: mean over rows of the PD-aligned map, trough moved to the
    centre and normalised to -1. Cells whose trough is off-centre or whose surround peak exceeds
    the largest surround/centre ratio are dropped (prepare_shifted_profiles.m).

    aligned: [cell x row x col]. Returns (profiles [x, cell], kept cell indices).
    """
    project = aligned.mean(axis=1).T                    # [x, cell]
    trough = project.argmin(axis=0)
    valid = np.flatnonzero((trough > 34) & (trough < 64))   # MATLAB 35 < I < 65
    p = project[:, valid]
    p = -p / p.min(axis=0)
    shifted = np.column_stack([np.roll(p[:, i], TROUGH_IDX - p[:, i].argmin()) for i in range(p.shape[1])])
    shifted = -shifted / shifted.min(axis=0)
    too_big = (shifted[ND_RANGE].max(axis=0) > surround_cap) | (shifted[PD_RANGE].max(axis=0) > surround_cap)
    return shifted[:, ~too_big], valid[~too_big]


def surround_pd_nd(profiles):
    """95th percentile of the profile on the null (ND) and preferred (PD) side of the trough."""
    nd = np.percentile(profiles[ND_RANGE], 95, axis=0, method="hazen")   # = MATLAB prctile
    pd_ = np.percentile(profiles[PD_RANGE], 95, axis=0, method="hazen")
    return nd, pd_


def signrank(x, y):
    """Two-sided Wilcoxon signed-rank as MATLAB signrank: exact for n <= 15, else normal
    approximation without continuity correction."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    method = "exact" if np.count_nonzero(x - y) <= 15 else "approx"
    res = wilcoxon(x, y, method=method, correction=False)
    return len(x), res.statistic, res.pvalue
