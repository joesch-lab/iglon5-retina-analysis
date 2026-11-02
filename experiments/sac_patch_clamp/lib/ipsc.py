"""IPSC measurement used for all optogenetic protocols (ramp, BMI, 10 Hz).

All protocols deliver the light pulse at 500 ms. The baseline is the mean current
in the 50 ms before the pulse; the IPSC peak is the maximum of the
baseline-corrected current between 500 and 600 ms (outward IPSCs, positive).
"""
import numpy as np

STIM_ON_S = 0.5
BASELINE_WIN_S = (STIM_ON_S - 0.05, STIM_ON_S)
PEAK_WIN_S = (0.5, 0.6)

# Stored traces are resampled to a common rate (recordings are 20 or 50 kHz).
TRACE_FS_HZ = 20000


def baseline_correct(t, i, win=BASELINE_WIN_S):
    return i - np.mean(i[(t >= win[0]) & (t < win[1])])


def peak(t, i_corr, win=PEAK_WIN_S):
    """Peak amplitude (pA) and latency to peak from light onset (ms)."""
    mask = (t >= win[0]) & (t <= win[1])
    k = int(np.argmax(i_corr[mask]))
    return float(i_corr[mask][k]), float((t[mask][k] - STIM_ON_S) * 1000)


def time_axis(window, fs=TRACE_FS_HZ):
    n = int(round((window[1] - window[0]) * fs)) + 1
    return window[0] + np.arange(n) / fs


def resample(t, y, window, fs=TRACE_FS_HZ):
    return np.interp(time_axis(window, fs), t, y)


def mean_sem(mat, axis=0):
    """Mean and SEM (ddof=1) across rows, ignoring NaN."""
    mat = np.asarray(mat, dtype=float)
    n = np.sum(~np.isnan(mat), axis=axis)
    return np.nanmean(mat, axis=axis), np.nanstd(mat, axis=axis, ddof=1) / np.sqrt(n)
