"""Release parameters from a 10 Hz train (cumulative IPSC amplitude method).

A line is fitted to the cumulative IPSC amplitude of the last 5 stimuli
(stimuli 26-30). RRP = y-intercept, replenishment rate = slope,
Pr = IPSC1 / RRP.
"""
import numpy as np
from scipy.stats import linregress

N_PULSES = 30
PULSE_INTERVAL_S = 0.1
FIT_STIMS = np.arange(25, 30)  # 0-based stimulus index, i.e. stimuli 26-30


def release_metrics(cumulative_amp, fit_stims=FIT_STIMS):
    y = np.asarray(cumulative_amp, dtype=float)
    stim = np.arange(len(y))
    fit = linregress(stim[fit_stims], y[fit_stims])
    rrp = fit.intercept
    return {
        "ipsc1_pA": y[0],
        "rrp_pA": rrp,
        "pr": y[0] / rrp if rrp != 0 else np.nan,
        "replenishment_pA_per_stim": fit.slope,
        "fit_r": fit.rvalue,
    }


def pulse_times_s(stim_on_s=0.5, n_pulses=N_PULSES, interval_s=PULSE_INTERVAL_S):
    return stim_on_s + np.arange(n_pulses) * interval_s
