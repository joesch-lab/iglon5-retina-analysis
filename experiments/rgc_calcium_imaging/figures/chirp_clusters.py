"""Figure 4c-d and Extended Data Figure 10c-f: RGC functional clusters from chirp responses.

Clustered cells: chirp quality index > 0.45 (WT 2,298 / 7 retinas, KO 3,443 / 11 retinas); 14 GMM clusters
computed on WT and KO together (labels from the original analysis).
Fig 4c: heat maps of the normalised responses sorted by cluster, equal random subsample (2,298 per genotype).
Fig 4d: fraction of each retina's clustered cells in each cluster; Mann-Whitney U per cluster on retinas,
        Benjamini-Hochberg over the 14 clusters.
ED10c, e: heat maps of all clustered cells.   ED10d, f: mean +- SD per cluster.
Reproduces figure_chirp_is_preserved.m (retina_analysis_Matlab).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import chirp, stats  # noqa: E402
from common import style  # noqa: E402

N_CLUSTERS = 14
SEED = 0   # the published subsample (MATLAB randperm) was not seeded


def heatmap(cells, maps, stim, rows, title, fname, scale=200):
    rate = stim["frame_rate_hz"]
    cl = cells["cluster"].to_numpy()[rows]
    order = np.argsort(cl, kind="stable")
    m = maps["chirp_norm"][rows][order]
    cl = cl[order]
    n_t = m.shape[1]
    fig = plt.figure(figsize=(2.6, 3.4))
    ax = fig.add_axes([0.12, 0.2, 0.7, 0.72])
    im = ax.imshow(m, aspect="auto", cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest",
                   extent=[0, n_t / rate, len(m), 0])
    bounds = np.flatnonzero(np.diff(cl)) + 1
    for b in bounds:
        ax.axhline(b, color="k", ls="--", lw=0.4)
    ax.set_yticks([])
    ax.set_xticks([0, 30])
    ax.set_xlabel("Time (s)")
    ax.set_title(title, fontsize=8, color=style.COLORS[title.split()[0]])
    ax.plot([n_t / rate + 0.6] * 2, [0, scale], color="k", lw=1, clip_on=False)
    ax.text(n_t / rate + 1.1, scale / 2, f"{scale}\ncells", fontsize=6, va="center")
    gax = fig.add_axes([0.06, 0.2, 0.035, 0.72], sharey=ax)
    gax.imshow(cl[:, None], aspect="auto", cmap=ListedColormap(style.matlab_lines(N_CLUSTERS)),
               vmin=0.5, vmax=N_CLUSTERS + 0.5, interpolation="nearest", extent=[0, 1, len(m), 0])
    centres = np.r_[0, bounds] + np.diff(np.r_[0, bounds, len(m)]) / 2
    for c, y in zip(np.unique(cl), centres):
        gax.text(-0.3, y, str(c), ha="right", va="center", fontsize=6)
    gax.axis("off")
    cax = fig.add_axes([0.9, 0.5, 0.025, 0.15])
    fig.colorbar(im, cax=cax, ticks=[-1, 1])
    cax.tick_params(labelsize=6)
    style.stimulus_axes(fig, ax, stim, gap=0.04, labelpad=16)
    fig.savefig(config.OUTPUT_DIR / fname)
    plt.close(fig)


def cluster_means(cells, maps, stim, g, fname):
    rate = stim["frame_rate_hz"]
    fig, axes = plt.subplots(3, 5, figsize=(5.2, 2.8), sharex=True)
    for c, ax in zip(range(1, N_CLUSTERS + 1), axes.flat):
        m = maps["chirp_norm"][((cells["genotype"] == g) & (cells["cluster"] == c)).to_numpy()].astype(float)
        t = np.arange(m.shape[1]) / rate
        mu, sd = m.mean(axis=0), m.std(axis=0)          # SD normalised by N, as std(x, 1) in MATLAB
        ax.plot(t, mu + sd, color=style.SD_COLORS[g], lw=0.5)
        ax.plot(t, mu - sd, color=style.SD_COLORS[g], lw=0.5)
        ax.plot(t, mu, color=style.COLORS[g], lw=1.2)
        ax.set_title(f"{c} (n = {len(m)})", fontsize=6)
        ax.axis("off")
    axes.flat[-1].axis("off")
    fig.suptitle(f"{g}: mean ± SD per cluster (0-30 s)", fontsize=7)
    fig.savefig(config.OUTPUT_DIR / fname)
    plt.close(fig)


def plot_proportions(prop, q):
    fig, ax = plt.subplots(figsize=(2.2, 3.2))
    off = 0.15
    for c in range(1, N_CLUSTERS + 1):
        for g, dy in (("WT", -off), ("KO", off)):
            v = prop.loc[g, c].to_numpy()
            ax.scatter(v, np.full(len(v), c + dy), s=6, color=style.COLORS[g], linewidths=0)
            ax.plot([v.mean()] * 2, [c + dy - 0.2, c + dy + 0.2], color=style.COLORS[g], lw=1.5)
    x_max = prop.to_numpy().max() + 0.03
    for c in range(1, N_CLUSTERS + 1):
        ax.text(x_max, c, stats.stars(q[c - 1]), va="center", fontsize=6)
    ax.set_ylim(N_CLUSTERS + 0.7, 0.3)
    ax.set_yticks(range(1, N_CLUSTERS + 1))
    ax.set_ylabel("Cluster ID")
    ax.set_xlim(0, x_max + 0.05)
    ax.set_xlabel("Proportion of cells per retina")
    for g, y in (("WT", 0.08), ("KO", 0.03)):
        ax.text(0.8, y, g, color=style.COLORS[g], transform=ax.transAxes, ha="right", fontsize=7)
    return fig


def main():
    style.setup()
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    cells, maps, stim = chirp.load(config.CHIRP_PATH)
    clustered = {g: np.flatnonzero(((cells["genotype"] == g) & cells["passes_qi"]).to_numpy()) for g in style.GENOTYPES}

    # Fig 4c: equal-size random subsample; ED10 c, e: all clustered cells
    n_min = min(len(v) for v in clustered.values())
    rng = np.random.default_rng(SEED)
    for g in style.GENOTYPES:
        sub = np.sort(rng.choice(clustered[g], n_min, replace=False))
        heatmap(cells, maps, stim, sub, f"{g} (n = {n_min})", f"fig4c_chirp_heatmap_{g}.pdf")
        n_ret = cells.loc[clustered[g], "retina_id"].nunique()
        heatmap(cells, maps, stim, clustered[g], f"{g} (n = {len(clustered[g])}, {n_ret} retinas)",
                f"ed10{'c' if g == 'WT' else 'e'}_chirp_heatmap_{g}.pdf")
        cluster_means(cells, maps, stim, g, f"ed10{'d' if g == 'WT' else 'f'}_cluster_means_{g}.pdf")

    # Fig 4d
    prop = chirp.cluster_proportions(cells)
    rows = []
    for c in range(1, N_CLUSTERS + 1):
        wt, ko = prop.loc["WT", c], prop.loc["KO", c]
        w, p = stats.ranksum(wt, ko)
        rows.append({"panel": "4d", "cluster": c, "test": "Mann-Whitney U (exact, as MATLAB ranksum), retinas",
                     "n": f"WT {len(wt)} retinas, KO {len(ko)} retinas", "WT mean": wt.mean(), "KO mean": ko.mean(),
                     "rank_sum": w, "p": p})
    st = pd.DataFrame(rows)
    st["q_FDR"] = stats.fdr_bh(st["p"])
    plot_proportions(prop, st["q_FDR"].to_numpy()).savefig(config.OUTPUT_DIR / "fig4d_cluster_proportions.pdf")
    st.to_csv(config.OUTPUT_DIR / "fig4d_stats.csv", index=False)
    prop.reset_index().rename_axis(None, axis=1).to_csv(config.OUTPUT_DIR / "fig4d_source_data.csv", index=False)
    counts = cells[cells["passes_qi"]].groupby(["genotype", "cluster"]).size().unstack(0)
    counts.to_csv(config.OUTPUT_DIR / "ed10_cluster_cell_counts.csv")
    with pd.option_context("display.width", 200):
        print(st.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
