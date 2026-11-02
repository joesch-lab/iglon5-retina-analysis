"""Figure 5 g-h: SAC -> SAC IPSCs evoked by light pulses of increasing duration (0.02-0.58 ms).

g: average IPSC at the longest pulse (top) and input-output curve (bottom), mean +- SEM across retinas
h: peak amplitude and latency (mean of the last 3 sweeps per cell), one point per retina

Statistics on retina means: Mann-Whitney U, two-sided, WT vs KO.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import dataset, ipsc, plots  # noqa: E402
from common import style  # noqa: E402

LAST_N_SWEEPS = 3
XLIM_S = (0.49, 0.70)


def retina_mean(values, cells, genotype):
    """Average rows of `values` (one per cell) within each retina of one genotype."""
    sub = cells[cells["genotype"] == genotype]
    return np.vstack([values[g.index].mean(axis=0) for _, g in sub.groupby("retina_id")])


def plot_traces_and_io(d, cells):
    fig, (ax_t, ax_io) = plt.subplots(2, 1, figsize=(2.2, 3.0), gridspec_kw=dict(height_ratios=[1, 2.2]))
    last = len(d["stim_ms"]) - 1
    t = d["t_s"]
    for genotype in style.GENOTYPES:
        c = style.COLORS[genotype]
        mean, sem = ipsc.mean_sem(retina_mean(d["trace_pA"][:, last, :], cells, genotype))
        ax_t.plot(t, mean, color=c, lw=1)
        ax_t.fill_between(t, mean - sem, mean + sem, color=c, alpha=0.2, lw=0)

        io = retina_mean(d["peak_pA"], cells, genotype)
        mean, sem = ipsc.mean_sem(io)
        ax_io.plot(d["stim_ms"], mean, color=c, lw=1.2)
        ax_io.errorbar(d["stim_ms"], mean, yerr=sem, fmt="o", color=c, ms=3, mfc="white", mew=1,
                       capsize=2, elinewidth=0.8, label=f"{genotype} (n = {io.shape[0]} retinas)")
    ax_t.axvspan(ipsc.STIM_ON_S, ipsc.STIM_ON_S + d["stim_ms"][last] / 1000, color=style.LIGHT_COLOR)
    ax_t.set_xlim(*XLIM_S)
    ax_t.set_xlabel("Time (s)")
    ax_t.set_ylabel("IPSC (pA)")
    ax_io.set_xlabel("light duration (ms)")
    ax_io.set_ylabel("IPSC amplitude (pA)")
    ax_io.set_ylim(0, None)
    ax_io.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    return fig


def main():
    style.setup()
    d = dataset.load(config.DATASET_PATH)["ramp"]
    cells = dataset.struct_to_table(d["cells"])
    cells["peak_pA"] = d["peak_pA"][:, -LAST_N_SWEEPS:].mean(axis=1)
    cells["peak_latency_ms"] = d["peak_latency_ms"][:, -LAST_N_SWEEPS:].mean(axis=1)
    retina = cells.groupby(["retina_id", "genotype"], as_index=False)[["peak_pA", "peak_latency_ms"]].mean()
    n_cells = cells.groupby("genotype").size()

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_traces_and_io(d, cells).savefig(config.OUTPUT_DIR / "fig5g_ramp_traces_io.pdf")

    fig, axes = plt.subplots(1, 2, figsize=(2.6, 1.8))
    rows = []
    for ax, col, label in zip(axes, ["peak_pA", "peak_latency_ms"], ["Peak amplitude (pA)", "Peak latency (ms)"]):
        by_g = {g: retina.loc[retina["genotype"] == g, col].to_numpy() for g in style.GENOTYPES}
        u = mannwhitneyu(by_g["WT"], by_g["KO"], alternative="two-sided")
        plots.box_with_points(ax, by_g)
        ax.set_ylim(0, None)
        ax.set_ylabel(label)
        plots.significance(ax, u.pvalue)
        rows.append({"panel": "5h", "comparison": f"{col}, WT vs KO", "test": "Mann-Whitney U, two-sided",
                     "n": (f"WT {len(by_g['WT'])} retinas ({n_cells['WT']} cells), "
                           f"KO {len(by_g['KO'])} retinas ({n_cells['KO']} cells)"),
                     "statistic": u.statistic, "p": u.pvalue})
    fig.tight_layout()
    fig.savefig(config.OUTPUT_DIR / "fig5h_ramp_peak_latency.pdf")

    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "fig5gh_stats.csv", index=False)
    retina.to_csv(config.OUTPUT_DIR / "fig5h_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
