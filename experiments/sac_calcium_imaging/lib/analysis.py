"""Cell selection, RF and chirp measures for the SAC imaging data (Figure 6 c-i).

Ported from retina_analysis_Matlab/SACs analysis (compare_SAcs_RFs.m, compare_SAcs_chirp.m,
compute_radial_profile_rf.m). MATLAB indices in comments are 1-based; the code is 0-based.
"""
import numpy as np
import pandas as pd
import scipy.io
from scipy.stats import mannwhitneyu

GENOTYPES = ["WT", "KO"]
SNR_THR_DB = 15            # good RF, as in Gupta et al. 2023
QI_THR = 0.4               # chirp quality index, Baden et al. 2016
MIN_CELLS_PER_RETINA = 5
PIXEL_UM = 10
RADIUS_PX = 40

# chirp epochs (10 Hz frames); MATLAB 20:32, 80:164, 180:262
EPOCH_ON1 = slice(19, 32)
EPOCH_AMP = slice(79, 164)
EPOCH_FREQ = slice(179, 262)
N_BINS = 4
HEATMAP_SORT = slice(199, 250)   # MATLAB 200:250


def load(path):
    d = scipy.io.loadmat(path, simplify_cells=True)
    cells = pd.DataFrame(d["cells"])
    cells["is_on"] = cells["is_on"].astype(bool)
    fovs = pd.DataFrame(d["fovs"])
    return cells, d["maps"], fovs, d["stimulus"]


# ---------------------------------------------------------------------------- selection

def good_rf(cells):
    return cells["snr_db"] > SNR_THR_DB


def quality_index(chirp_rep):
    """Baden et al. 2016 on repeats 2-6: Var_t(mean over repeats) / mean over repeats(Var_t)."""
    r = chirp_rep[:, :, 1:6].astype(float)            # [cell x frame x repeat]
    num = r.mean(axis=2).var(axis=1)
    den = r.var(axis=1).mean(axis=1)
    return num / den


def retinas_with_min_cells(cells, mask, min_n=MIN_CELLS_PER_RETINA):
    """Keep cells of retinas with at least min_n selected cells."""
    counts = cells[mask].groupby("retina_id").size()
    return mask & cells["retina_id"].isin(counts[counts >= min_n].index)


# ---------------------------------------------------------------------------- RF

def radial_profiles(spatial, radius=RADIUS_PX, dr=1):
    """Mean RF value in 1-px annuli around the map centre (compute_radial_profile_rf.m).

    spatial: [cell x row x col]. Returns (profiles [cell x bin], bin centres in px).
    """
    n_row, n_col = spatial.shape[1:]
    cy, cx = (n_row - 1) / 2, (n_col - 1) / 2
    yy, xx = np.mgrid[0:n_row, 0:n_col]
    r = np.hypot(xx - cx, yy - cy)
    edges = np.arange(0, radius + dr, dr)
    inside = r <= radius
    bins = np.minimum(np.floor(r[inside] / dr).astype(int), len(edges) - 2)   # last bin includes the edge
    n_bins = len(edges) - 1
    counts = np.bincount(bins, minlength=n_bins)
    vals = spatial[:, inside]
    prof = np.stack([np.bincount(bins, weights=v, minlength=n_bins) for v in vals]) / counts
    return prof, edges[:-1] + dr / 2


# ---------------------------------------------------------------------------- chirp

def shift_trace(x, lag):
    """Shift by lag frames (positive = later), NaN-padded (shift_chirp_trace in compare_SAcs_chirp.m)."""
    y = np.full_like(x, np.nan, dtype=float)
    if lag > 0:
        y[lag:] = x[:-lag]
    elif lag < 0:
        y[:lag] = x[-lag:]
    else:
        y = x.astype(float)
    return y


def lag_corrected(cells, fovs, traces):
    lag = cells["rec_id"].map(fovs.set_index("rec_id")["chirp_lag_frames"]).to_numpy().astype(int)
    return np.stack([shift_trace(t, l) for t, l in zip(traces, lag)])


def matlab_round(x):
    return np.floor(np.asarray(x) + 0.5).astype(int)


def bin_means(trace, epoch, n_bins=N_BINS):
    seg = trace[epoch]
    edges = matlab_round(np.linspace(1, len(seg) + 1, n_bins + 1)) - 1
    return np.array([np.nanmean(seg[edges[b]:edges[b + 1]]) for b in range(n_bins)])


def peak(trace, epoch):
    """95th percentile in the window (MATLAB prctile, NaN ignored)."""
    return np.nanpercentile(trace[epoch], 95, method="hazen")


# ---------------------------------------------------------------------------- statistics

def retina_means(df, value_cols):
    return df.groupby(["genotype", "retina_id"], as_index=False)[value_cols].mean()


def ranksum(wt, ko):
    """Two-sided Wilcoxon rank-sum (MATLAB ranksum: exact for small samples)."""
    return mannwhitneyu(wt, ko, alternative="two-sided", method="auto")


def fdr_bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    m = len(p)
    q = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1)
    return out
