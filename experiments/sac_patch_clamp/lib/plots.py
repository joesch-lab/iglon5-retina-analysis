"""Small plotting helpers shared by the Figure 5 scripts."""
import numpy as np

from common import style


def box_with_points(ax, values_by_group, groups=style.GENOTYPES, jitter=0.12, seed=0):
    """Grey box (median, IQR, 1.5 IQR whiskers) with the individual values on top."""
    rng = np.random.default_rng(seed)
    data = [np.asarray(values_by_group[g], dtype=float) for g in groups]
    data = [v[~np.isnan(v)] for v in data]
    ax.boxplot(data, positions=range(len(groups)), widths=0.5, showfliers=False, patch_artist=True,
               boxprops=dict(facecolor="lightgray", edgecolor="0.3", linewidth=0.8),
               medianprops=dict(color="0.3", linewidth=0.8),
               whiskerprops=dict(color="0.3", linewidth=0.8), capprops=dict(color="0.3", linewidth=0.8))
    for k, (g, v) in enumerate(zip(groups, data)):
        ax.scatter(k + rng.uniform(-jitter, jitter, len(v)), v, s=8, color=style.COLORS[g], zorder=3, linewidths=0)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups)
    for tick, g in zip(ax.get_xticklabels(), groups):
        tick.set_color(style.COLORS[g])
    ax.set_xlim(-0.6, len(groups) - 0.4)


def significance(ax, p, x=(0, 1), y=None, height=0.03):
    """Bar with n.s. / * / ** / *** above two groups."""
    label = "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"
    lo, hi = ax.get_ylim()
    y = hi if y is None else y
    ax.plot(x, [y, y], color="black", lw=0.8)
    ax.text(np.mean(x), y + height * (hi - lo), label, ha="center", va="bottom")
    ax.set_ylim(lo, y + 0.12 * (hi - lo))
