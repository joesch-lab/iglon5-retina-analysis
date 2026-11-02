"""Chirp dataset: loading and response measures (figure_chirp_is_preserved.m, figure_chirp_DS_cells.m)."""
import numpy as np
import pandas as pd
import scipy.io

DSI_THR = 0.3
DSP_THR = 0.05
PEAK1 = slice(19, 40)     # MATLAB frames 20:40 (first light step)
PEAK2 = slice(59, 80)     # MATLAB frames 60:80 (second step)


def load(path):
    d = scipy.io.loadmat(path, simplify_cells=True)
    cells = pd.DataFrame(d["cells"])
    cells["passes_qi"] = cells["passes_qi"].astype(bool)
    cells["cluster"] = cells["cluster"].astype(int)
    return cells, d["maps"], d["stimulus"]


def is_ds(cells):
    return (cells["dsi"] > DSI_THR) & (cells["dsp"] < DSP_THR)


def peak(traces, window):
    """95th percentile in the window (MATLAB prctile)."""
    return np.percentile(traces[:, window], 95, axis=1, method="hazen")


def cluster_proportions(cells):
    """Fraction of a retina's clustered (QI-passing) cells in each cluster. Rows: retinas."""
    c = cells[cells["passes_qi"]]
    counts = pd.crosstab([c["genotype"], c["retina_id"]], c["cluster"])
    return counts.div(counts.sum(axis=1), axis=0)
