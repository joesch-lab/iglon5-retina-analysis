"""Figure 5 i-k: release during 10 Hz optogenetic trains (30 pulses).

i: example recordings, all sweeps (grey) and their mean, WT and KO
j: cumulative IPSC amplitude per stimulus, mean +- SEM across retinas
k: RRP, release probability (Pr) and replenishment rate, one point per cell

Pulse amplitudes were measured in Clampfit. RRP / Pr / replenishment are computed from the
cumulative amplitude (lib/release.py). Statistics on retina means: Mann-Whitney U, two-sided.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import dataset, ipsc, plots, release  # noqa: E402
from common import style  # noqa: E402

METRICS = [("rrp_pA", "RRP (pA)"), ("pr", "Pr"), ("replenishment_pA_per_stim", "Replenishment rate")]
CLAMPFIT_COLUMNS = {"ipsc1_pA": "clampfit_ipsc1_pA", "rrp_pA": "clampfit_rrp_pA", "pr": "clampfit_pr",
                    "replenishment_pA_per_stim": "clampfit_replenishment_pA_per_stim"}


def plot_examples(examples):
    fig, axes = plt.subplots(2, 1, figsize=(2.6, 2.6), sharex=True, sharey=True)
    pulses = release.pulse_times_s()
    for ax, genotype in zip(axes, style.GENOTYPES):
        ex = examples[genotype]
        t, tr = ex["t_s"], np.atleast_2d(ex["trace_pA"])
        ax.plot(t, tr.T, color="0.75", lw=0.4)
        ax.plot(t, tr.mean(axis=0), color=style.COLORS[genotype], lw=0.8)
        top = tr.mean(axis=0).max() * 1.1
        ax.vlines(pulses, top, top * 1.08, color=style.LIGHT_COLOR, lw=0.8)
        ax.text(pulses[0], top * 1.12, "10 Hz", color=style.LIGHT_COLOR, va="bottom")
        ax.set_title(f"{genotype} ({ex['abf_file']})", color=style.COLORS[genotype], fontsize=6)
        ax.set_ylabel("IPSC (pA)")
    axes[-1].set_xlabel("Time (s)")
    axes[-1].set_xlim(t[0], t[-1])
    fig.tight_layout()
    return fig


def plot_cumulative(d, cells):
    fig, ax = plt.subplots(figsize=(2.0, 2.0))
    stim = np.arange(d["cumulative_amp_pA"].shape[1])  # 0 = first stimulus, as in the original figure
    for genotype in style.GENOTYPES:
        sub = cells[cells["genotype"] == genotype]
        per_retina = np.vstack([d["cumulative_amp_pA"][g.index].mean(axis=0) for _, g in sub.groupby("retina_id")])
        mean, sem = ipsc.mean_sem(per_retina)
        ax.errorbar(stim, mean, yerr=sem, fmt="o", color=style.COLORS[genotype], ms=2.5, capsize=1.5,
                    elinewidth=0.6, label=f"{genotype} (n = {per_retina.shape[0]} retinas)")
    ax.set_xlabel("Stimulus #")
    ax.set_ylabel("Cum. IPSC amplitude (pA)")
    ax.set_xlim(-1, 31)
    ax.set_ylim(0, None)
    ax.legend(frameon=False, loc="upper left")
    return fig


def main():
    style.setup()
    d = dataset.load(config.DATASET_PATH)["train_10hz"]
    cells = dataset.struct_to_table(d["cells"])
    metrics = pd.DataFrame([release.release_metrics(row) for row in d["cumulative_amp_pA"]])
    cells = pd.concat([cells, metrics], axis=1)

    # recomputed metrics should reproduce the original Clampfit/Excel analysis
    for ours, theirs in CLAMPFIT_COLUMNS.items():
        rel = np.abs(cells[ours] - cells[theirs]) / np.abs(cells[theirs])
        print(f"{ours:<28} max relative difference to original analysis: {rel.max():.2e}")

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_examples(d["example"]).savefig(config.OUTPUT_DIR / "fig5i_10hz_examples.pdf")
    plot_cumulative(d, cells).savefig(config.OUTPUT_DIR / "fig5j_10hz_cumulative.pdf")

    retina = cells.groupby(["retina_id", "genotype"], as_index=False)[[m for m, _ in METRICS] + ["ipsc1_pA"]].mean()
    n_cells = cells.groupby("genotype").size()
    fig, axes = plt.subplots(1, len(METRICS), figsize=(3.6, 1.8))
    rows = []
    for ax, (col, label) in zip(axes, METRICS):
        plots.box_with_points(ax, {g: cells.loc[cells["genotype"] == g, col].to_numpy() for g in style.GENOTYPES})
        wt, ko = (retina.loc[retina["genotype"] == g, col] for g in style.GENOTYPES)
        u = mannwhitneyu(wt, ko, alternative="two-sided")
        ax.set_ylim(0, None)
        ax.set_ylabel(label)
        plots.significance(ax, u.pvalue)
        rows.append({"panel": "5k", "comparison": f"{col}, WT vs KO (retina means)", "test": "Mann-Whitney U, two-sided",
                     "n": (f"WT {len(wt)} retinas ({n_cells['WT']} cells), "
                           f"KO {len(ko)} retinas ({n_cells['KO']} cells)"),
                     "statistic": u.statistic, "p": u.pvalue})
    fig.tight_layout()
    fig.savefig(config.OUTPUT_DIR / "fig5k_10hz_release_metrics.pdf")

    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "fig5ijk_stats.csv", index=False)
    cells.to_csv(config.OUTPUT_DIR / "fig5k_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
