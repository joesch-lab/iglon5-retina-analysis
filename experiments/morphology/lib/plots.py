"""Small plotting and statistics helpers shared by the morphology scripts."""
import numpy as np
from scipy.stats import mannwhitneyu

from common import style

BOX_STYLE = dict(showfliers=False, patch_artist=True,
                 boxprops=dict(facecolor="lightgray", edgecolor="0.3", linewidth=0.8),
                 medianprops=dict(color="0.3", linewidth=0.8),
                 whiskerprops=dict(color="0.3", linewidth=0.8), capprops=dict(color="0.3", linewidth=0.8))


def _box(ax, values, position, genotype, width, jitter, rng):
    v = np.asarray(values, dtype=float)
    v = v[~np.isnan(v)]
    ax.boxplot([v], positions=[position], widths=width, **BOX_STYLE)
    ax.scatter(position + rng.uniform(-jitter, jitter, len(v)), v, s=8, color=style.COLORS[genotype],
               zorder=3, linewidths=0)


def box_with_points(ax, df, col, groups=style.GENOTYPES, jitter=0.12, seed=0):
    """WT vs KO: grey box (median, IQR, 1.5 IQR whiskers) with the individual values on top."""
    rng = np.random.default_rng(seed)
    for k, g in enumerate(groups):
        _box(ax, df.loc[df["genotype"] == g, col], k, g, 0.5, jitter, rng)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups)
    for tick, g in zip(ax.get_xticklabels(), groups):
        tick.set_color(style.COLORS[g])
    ax.set_xlim(-0.6, len(groups) - 0.4)


def grouped_box_with_points(ax, df, col, by, levels, groups=style.GENOTYPES, jitter=0.06, seed=0):
    """WT and KO side by side for each level of `by` (e.g. layer GCL / INL)."""
    rng = np.random.default_rng(seed)
    offsets = np.array([-0.2, 0.2])
    for k, level in enumerate(levels):
        for off, g in zip(offsets, groups):
            _box(ax, df.loc[(df[by] == level) & (df["genotype"] == g), col], k + off, g, 0.32, jitter, rng)
    ax.set_xticks(range(len(levels)))
    ax.set_xticklabels(levels)
    ax.set_xlim(-0.6, len(levels) - 0.4)


def genotype_legend(ax, loc="upper right"):
    for g in style.GENOTYPES:
        ax.scatter([], [], s=8, color=style.COLORS[g], label=g)
    ax.legend(frameon=False, loc=loc, handletextpad=0.1)


def significance(ax, p, x=(0, 1), y=None, height=0.03):
    """Bar with n.s. / * / ** / *** above two groups."""
    label = "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"
    lo, hi = ax.get_ylim()
    y = hi if y is None else y
    ax.plot(x, [y, y], color="black", lw=0.8)
    ax.text(np.mean(x), y + height * (hi - lo), label, ha="center", va="bottom")
    ax.set_ylim(lo, y + 0.12 * (hi - lo))


def mwu_wt_vs_ko(df, col, panel, comparison, unit):
    """Two-sided Mann-Whitney U, WT vs KO. Returns one row of the stats table."""
    wt, ko = (df.loc[df["genotype"] == g, col].dropna() for g in style.GENOTYPES)
    u = mannwhitneyu(wt, ko, alternative="two-sided")
    return {"panel": panel, "comparison": comparison, "test": "Mann-Whitney U, two-sided",
            "n": f"WT {len(wt)} {unit}, KO {len(ko)} {unit}",
            "WT median": wt.median(), "KO median": ko.median(), "statistic": u.statistic, "p": u.pvalue}
