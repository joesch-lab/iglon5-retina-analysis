"""Figure 5 e-f: SAC -> SAC IPSCs are blocked by bicuculline (BMI) and recover after wash.

e: average IPSC (mean +- SEM across retinas) at baseline, in BMI and after wash, WT and KO
f: peak IPSC amplitude per retina in each phase

Statistics on retina means: one-sided Wilcoxon signed-rank (baseline > BMI, all retinas);
Mann-Whitney U on % block, WT vs KO.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import dataset, ipsc, plots  # noqa: E402
from common import style  # noqa: E402

PHASES = ["control", "bmi", "wash"]
PHASE_LABELS = {"control": "baseline", "bmi": "BMI", "wash": "wash"}
PHASE_STYLE = {"control": dict(color="0.45", ls="--"), "bmi": dict(color="red", ls="-"),
               "wash": dict(color="dodgerblue", ls="-")}
XLIM_S = (0.48, 0.70)


def phase_masks(d):
    return {p: d[f"is_{p}"].astype(bool) for p in PHASES}


def cell_peaks(d, cells):
    masks = phase_masks(d)
    for p in PHASES:
        cells[f"{p}_peak_pA"] = [d["peak_pA"][c, masks[p][c]].mean() for c in range(len(cells))]
    return cells


def retina_phase_traces(d, cells, genotype, phase):
    """One trace per retina: mean over the phase sweeps of each cell, then over cells."""
    mask = phase_masks(d)[phase]
    out = []
    for _, g in cells[cells["genotype"] == genotype].groupby("retina_id"):
        out.append(np.mean([np.nanmean(d["trace_pA"][c, mask[c]], axis=0) for c in g.index], axis=0))
    return np.vstack(out)


def plot_traces(d, cells):
    fig, axes = plt.subplots(1, 2, figsize=(3.2, 1.8), sharey=True)
    t = d["t_s"]
    for ax, genotype in zip(axes, style.GENOTYPES):
        for p in PHASES:
            mat = retina_phase_traces(d, cells, genotype, p)
            mean, sem = ipsc.mean_sem(mat)
            ax.plot(t, mean, lw=1, label=PHASE_LABELS[p], **PHASE_STYLE[p])
            ax.fill_between(t, mean - sem, mean + sem, color=PHASE_STYLE[p]["color"], alpha=0.2, lw=0)
        ax.axvline(ipsc.STIM_ON_S, color=style.LIGHT_COLOR, lw=1)
        ax.set_xlim(*XLIM_S)
        ax.set_title(f"{genotype} (n = {mat.shape[0]} retinas)", color=style.COLORS[genotype])
        ax.set_xlabel("Time (s)")
    axes[0].set_ylabel("IPSC (pA)")
    axes[0].legend(frameon=False, fontsize=6)
    return fig


def plot_peaks(retina, p_bmi):
    fig, ax = plt.subplots(figsize=(1.8, 1.8))
    cols = [f"{p}_peak_pA" for p in PHASES]
    for _, r in retina.iterrows():
        ax.plot(range(3), r[cols], "-o", color=style.COLORS[r["genotype"]], ms=3, lw=0.8, alpha=0.8)
    ax.set_xticks(range(3))
    ax.set_xticklabels([PHASE_LABELS[p] for p in PHASES])
    ax.set_xlim(-0.4, 2.4)
    ax.set_ylim(0, None)
    ax.set_ylabel("IPSC amplitude (pA)")
    plots.significance(ax, p_bmi, x=(0, 1))
    for k, g in enumerate(style.GENOTYPES):
        ax.text(1.0, 0.95 - 0.08 * k, g, color=style.COLORS[g], transform=ax.transAxes, ha="right", va="top")
    return fig


def main():
    style.setup()
    d = dataset.load(config.DATASET_PATH)["bmi"]
    cells = cell_peaks(d, dataset.struct_to_table(d["cells"]))
    retina = cells.groupby(["retina_id", "genotype"], as_index=False)[[f"{p}_peak_pA" for p in PHASES]].mean()
    retina["block_pct"] = (retina["control_peak_pA"] - retina["bmi_peak_pA"]) / retina["control_peak_pA"] * 100

    w = wilcoxon(retina["control_peak_pA"], retina["bmi_peak_pA"], alternative="greater")
    wt, ko = (retina.loc[retina["genotype"] == g, "block_pct"] for g in style.GENOTYPES)
    u = mannwhitneyu(wt, ko, alternative="two-sided")
    n_cells = cells.groupby("genotype").size()
    stats = pd.DataFrame([
        {"panel": "5f", "comparison": "baseline > BMI peak (all retinas)", "test": "Wilcoxon signed-rank, one-sided",
         "n": f"{len(retina)} retinas ({len(cells)} cells)", "statistic": w.statistic, "p": w.pvalue},
        {"panel": "5f", "comparison": "% block WT vs KO", "test": "Mann-Whitney U, two-sided",
         "n": f"WT {len(wt)} retinas ({n_cells['WT']} cells), KO {len(ko)} retinas ({n_cells['KO']} cells)",
         "statistic": u.statistic, "p": u.pvalue},
    ])

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_traces(d, cells).savefig(config.OUTPUT_DIR / "fig5e_bmi_traces.pdf")
    plot_peaks(retina, w.pvalue).savefig(config.OUTPUT_DIR / "fig5f_bmi_peaks.pdf")
    stats.to_csv(config.OUTPUT_DIR / "fig5ef_stats.csv", index=False)
    retina.to_csv(config.OUTPUT_DIR / "fig5f_source_data.csv", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
