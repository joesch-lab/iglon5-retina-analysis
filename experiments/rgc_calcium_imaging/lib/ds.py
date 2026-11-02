"""Direction-selectivity dataset: loading and measures (fig_dsi_aligned_scripts.m, figure1_DSI_distribution.m,
fig_DSI_boxplot_num_neurons.m, not_norm_polarplot.m)."""
import numpy as np
import pandas as pd
import scipy.io
from scipy.stats import ks_2samp

GROUPS = {1: "Nasal", 2: "Dorsal", 3: "Temporal", 4: "Ventral"}
GROUP_COLORS = {1: "#EDB11F", 2: "#82009D", 3: "#D85426", 4: "#1772BA"}
N_DIR = 8


def load(path):
    d = scipy.io.loadmat(path, simplify_cells=True)
    cells = pd.DataFrame(d["cells"])
    for col in ["is_ds", "aligned"]:
        cells[col] = cells[col].astype(bool)
    cells["ds_type"] = [t if isinstance(t, str) and t else np.nan for t in cells["ds_type"]]   # '' loads as []
    return cells, d["maps"], d["examples"]


def angle_ret(cells):
    """PD angle in retinal coordinates (rad), from the aligned PD vector."""
    return np.arctan2(cells["v_ret"], cells["u_ret"])


def pd_aligned(resp, pd, angles):
    """Rotate each cell's direction responses so column 0 is its PD (get_aligned_responses):
    columns 0..7 = PD, +45, +90, ..., ND (4), ..."""
    idx = np.array([np.flatnonzero(np.isclose(angles, p))[0] for p in pd])
    cols = (idx[:, None] + np.arange(N_DIR)[None, :]) % N_DIR
    return np.take_along_axis(resp, cols, axis=1)


def percent_per_retina(cells):
    """Fig 4l-m: per retina, DS (ON + ON-OFF, manually classified) / all cells, ON-OFF / DS, ON / DS (%)."""
    t = cells.assign(on=cells["ds_type"] == "ON", onoff=cells["ds_type"] == "ON-OFF")
    r = t.groupby(["genotype", "retina_id"], as_index=False).agg(
        n_cells=("dsi", "size"), n_on=("on", "sum"), n_onoff=("onoff", "sum"),
        n_psig=("dsp", lambda p: (p < 0.05).sum()))
    ds = r["n_on"] + r["n_onoff"]
    r["pct_ds_of_all"] = 100 * ds / r["n_cells"]
    r["pct_onoff_of_ds"] = 100 * r["n_onoff"] / ds
    r["pct_on_of_ds"] = 100 * r["n_on"] / ds
    return r


def kstest2(x, y):
    """Two-sample KS test as MATLAB kstest2: returns (D, p) with MATLAB's asymptotic p-value
    (Kolmogorov distribution with the Stephens small-sample correction)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    d = ks_2samp(x, y).statistic
    n = len(x) * len(y) / (len(x) + len(y))
    lam = max((np.sqrt(n) + 0.12 + 0.11 / np.sqrt(n)) * d, 0)
    j = np.arange(1, 102)
    p = 2 * np.sum((-1) ** (j - 1) * np.exp(-2 * lam ** 2 * j ** 2))
    return d, float(min(max(p, 0), 1))


def cardinal_group(theta):
    """Group of each PD angle (rad, retinal coordinates): nearest of nasal (0), dorsal (90), temporal (180), ventral
    (270) degrees, as assign_cardinal in fig_dsi_aligned_permutation_control.m. Returns 1..4 as GROUPS."""
    card = np.deg2rad([0, 90, 180, 270])
    return np.argmin(np.abs(np.angle(np.exp(1j * (np.asarray(theta)[:, None] - card[None, :])))), axis=1) + 1


def _downsampled_difference(a, b, rng):
    n = min(len(a), len(b))
    return rng.choice(a, n, replace=False).mean() - rng.choice(b, n, replace=False).mean()


def permutation_test(wt, ko, n_perm=10000, n_down=1000, seed=0):
    """Permutation test of the difference in mean DSI within one PD group (fig_dsi_aligned_permutation_control.m,
    "Permutation within the directions"). The observed difference is the mean over n_down random downsamplings of
    the larger group to the size of the smaller one; the null distribution shuffles the genotype labels within the
    group n_perm times and downsamples the same way. Two-sided p = mean(|null| >= |observed|).
    Returns (observed WT - KO difference, p)."""
    wt, ko = np.asarray(wt, float), np.asarray(ko, float)
    rng = np.random.default_rng(seed)
    observed = np.mean([_downsampled_difference(wt, ko, rng) for _ in range(n_down)])
    pooled = np.concatenate([wt, ko])
    null = np.empty(n_perm)
    for i in range(n_perm):
        s = rng.permutation(pooled)
        null[i] = _downsampled_difference(s[:len(wt)], s[len(wt):], rng)
    return float(observed), float((np.abs(null) >= abs(observed)).mean())
