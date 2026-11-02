"""Shared plot helpers for the RGC panels."""
import numpy as np
from scipy.cluster.vq import kmeans2

from common import style


def violin(ax, values, pos, color, width=0.35, points=True, seed=0):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    parts = ax.violinplot([v], positions=[pos], widths=width, showextrema=False)
    for b in parts["bodies"]:
        b.set_facecolor(color)
        b.set_edgecolor("none")
        b.set_alpha(0.35)
    if points:
        rng = np.random.default_rng(seed)
        ax.scatter(pos + rng.uniform(-width / 4, width / 4, len(v)), v, s=1.5, color=color, alpha=0.6, linewidths=0)
    ax.plot([pos - width / 3, pos + width / 3], [v.mean()] * 2, color="white", lw=1.2, zorder=4)
    ax.plot([pos, pos], [v.mean() - v.std(ddof=1), v.mean() + v.std(ddof=1)], color="0.2", lw=0.8, zorder=4)


def box_points(ax, values_by_genotype, ylabel, seed=0):
    rng = np.random.default_rng(seed)
    for k, g in enumerate(style.GENOTYPES):
        v = np.asarray(values_by_genotype[g], float)
        ax.boxplot([v], positions=[k], widths=0.5, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor=style.COLORS[g], alpha=0.6, edgecolor="0.2", lw=0.8),
                   medianprops=dict(color="white", lw=1), whiskerprops=dict(color="0.2", lw=0.8),
                   capprops=dict(color="0.2", lw=0.8))
        ax.scatter(k + rng.uniform(-0.12, 0.12, len(v)), v, s=6, color="0.5", zorder=3, linewidths=0)
    ax.set_xticks([0, 1], style.GENOTYPES)
    for tick, g in zip(ax.get_xticklabels(), style.GENOTYPES):
        tick.set_color(style.COLORS[g])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel(ylabel)


def sig_bar(ax, x0, x1, y, p, h=0.0):
    from .stats import stars
    ax.plot([x0, x1], [y, y], color="k", lw=0.8)
    ax.text((x0 + x1) / 2, y + h, stars(p), ha="center", va="bottom", fontsize=7)


def pd_kmeans_groups(theta, k=4, seed=0):
    """k-means (k = 4) on unit PD vectors; groups numbered by increasing centroid angle (display only)."""
    xy = np.column_stack([np.cos(theta), np.sin(theta)])
    cent, lab = kmeans2(xy, k, minit="++", seed=seed)
    order = np.argsort(np.mod(np.arctan2(cent[:, 1], cent[:, 0]), 2 * np.pi))
    rank = np.empty(k, int)
    rank[order] = np.arange(k)
    return rank[lab]
