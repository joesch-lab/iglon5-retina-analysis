"""Extended Data Figure 11n-o: chirp responses of DSGCs, WT vs Iglon5 KO.

Cells: chirp quality index > 0.45 and DS (moving bar DSI > 0.3, shuffle p < 0.05): WT 214 cells / 7 retinas,
KO 305 cells / 11 retinas.
n: dF/F (mean over the 6 repeats) averaged over cells, mean +- SEM across cells.
o: peak response to the first (2-4 s) and second (6-8 s) light step: 95th percentile of dF/F in the window,
   averaged per retina; Mann-Whitney U on retinas (exact, as MATLAB ranksum).
Reproduces figure_chirp_DS_cells.m (retina_analysis_Matlab, Iglon5 version, commit 13140d6).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import chirp, stats  # noqa: E402
from common import style  # noqa: E402


def main():
    style.setup()
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    cells, maps, stim = chirp.load(config.CHIRP_PATH)
    sel = (cells["passes_qi"] & chirp.is_ds(cells)).to_numpy()
    d = cells[sel].copy()
    dff = maps["chirp_dff"][sel].astype(float)
    d["peak1_dff"] = chirp.peak(dff, chirp.PEAK1)
    d["peak2_dff"] = chirp.peak(dff, chirp.PEAK2)

    # n
    rate = stim["frame_rate_hz"]
    t = np.arange(dff.shape[1]) / rate
    fig, ax = plt.subplots(figsize=(2.4, 1.8))
    for g in style.GENOTYPES:
        m = dff[(d["genotype"] == g).to_numpy()]
        mu, sem = m.mean(axis=0), m.std(axis=0, ddof=1) / np.sqrt(len(m))
        ax.fill_between(t, mu - sem, mu + sem, color=style.COLORS[g], alpha=0.3, lw=0)
        ax.plot(t, mu, color=style.COLORS[g], lw=0.8, label=f"{g} (n = {len(m)})")
    ax.set_xlim(0, 30)
    ax.set_xticks([0, 30])
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Response (dF/F)")
    ax.set_title("DSGCs", fontsize=7)
    ax.legend(frameon=False, fontsize=6)
    style.stimulus_axes(fig, ax, stim)
    fig.savefig(config.OUTPUT_DIR / "ed11n_dsgc_chirp.pdf")

    # o
    ret = d.groupby(["genotype", "retina_id"], as_index=False).agg(
        n_cells=("dsi", "size"), peak1_dff=("peak1_dff", "mean"), peak2_dff=("peak2_dff", "mean"))
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(2.4, 1.8))
    rng = np.random.default_rng(0)
    for ax, col, label in zip(axes, ["peak1_dff", "peak2_dff"], ["Peak 1", "Peak 2"]):
        vals = {g: ret.loc[ret["genotype"] == g, col].to_numpy() for g in style.GENOTYPES}
        w, p = stats.ranksum(vals["WT"], vals["KO"])
        rows.append({"panel": "ED11o", "comparison": f"{label} response (dF/F)",
                     "test": "Mann-Whitney U (exact, as MATLAB ranksum), retina means",
                     "n": f"WT {len(vals['WT'])} retinas ({(d.genotype == 'WT').sum()} cells), "
                          f"KO {len(vals['KO'])} retinas ({(d.genotype == 'KO').sum()} cells)",
                     "WT mean": vals["WT"].mean(), "KO mean": vals["KO"].mean(), "rank_sum": w, "p": p})
        for k, g in enumerate(style.GENOTYPES):
            ax.scatter(k + rng.uniform(-0.1, 0.1, len(vals[g])), vals[g], s=8, color=style.COLORS[g], linewidths=0)
            ax.plot([k - 0.2, k + 0.2], [vals[g].mean()] * 2, color=style.COLORS[g], lw=1.2)
        top = max(v.max() for v in vals.values())
        ax.plot([0, 1], [top * 1.08] * 2, color="k", lw=0.8)
        ax.text(0.5, top * 1.09, stats.stars(p), ha="center", va="bottom", fontsize=7)
        ax.set_xticks([0, 1], style.GENOTYPES)
        for tick, g in zip(ax.get_xticklabels(), style.GENOTYPES):
            tick.set_color(style.COLORS[g])
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel(f"{label} response per retina (dF/F)")
    fig.tight_layout()
    fig.savefig(config.OUTPUT_DIR / "ed11o_peak_per_retina.pdf")

    st = pd.DataFrame(rows)
    st.to_csv(config.OUTPUT_DIR / "ed11o_stats.csv", index=False)
    ret.to_csv(config.OUTPUT_DIR / "ed11o_source_data.csv", index=False)
    d[["genotype", "recording_id", "retina_id", "dsi", "dsp", "qi", "peak1_dff", "peak2_dff"]].to_csv(
        config.OUTPUT_DIR / "ed11no_cells.csv", index=False)
    with pd.option_context("display.width", 200):
        print(st.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
