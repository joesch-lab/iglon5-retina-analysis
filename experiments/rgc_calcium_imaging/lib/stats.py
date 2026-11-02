"""Statistics matching the MATLAB functions used in the original analysis."""
from itertools import combinations

import numpy as np
from scipy.stats import mannwhitneyu, rankdata


def ranksum(x, y):
    """Two-sided Wilcoxon rank-sum test as MATLAB ranksum.

    MATLAB uses the exact distribution (enumerating all splits of the pooled tied ranks) when
    min(nx, ny) < 10 and nx + ny < 20, otherwise the normal approximation with tie correction
    and continuity correction. Returns (rank sum of the smaller sample, p).
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    if min(nx, ny) < 10 and nx + ny < 20:
        small, n_small = (x, nx) if nx <= ny else (y, ny)
        ranks = rankdata(np.concatenate([x, y]))
        w = ranks[:nx].sum() if nx <= ny else ranks[nx:].sum()
        dist = np.array([sum(c) for c in combinations(ranks, n_small)])
        p_lo, p_hi = np.mean(dist <= w + 1e-9), np.mean(dist >= w - 1e-9)
        return w, min(1.0, 2 * min(p_lo, p_hi))
    res = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic", use_continuity=True)
    return res.statistic, res.pvalue


def fdr_bh(p):
    """Benjamini-Hochberg adjusted p-values (q)."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(q, 1)
    return out


def stars(p):
    return "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"
