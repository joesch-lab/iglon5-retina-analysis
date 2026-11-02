"""Figure 6a: direction selectivity of RGCs across grating speeds, WT vs Iglon5 KO.

DS cells are selected once, at 250 um/s (1 cyc/s): DSI > 0.3 and shuffle p < 0.05. The same cells are
followed at every speed (no re-selection); DSI at each speed is the DSI measured at that speed.
Per retina: mean DSI of its DS cells at each speed (thin lines); mean +- SEM across retinas (thick).
Statistics: Wilcoxon rank-sum on retina means at each speed, Benjamini-Hochberg over the 4 speeds.
Reproduces compare_grating_one_speed_selected.m (retina_analysis_Matlab).
"""
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402

GENOTYPES = ["WT", "KO"]
COLORS = {"WT": "black", "KO": "#900000"}
SEL_SPEED_TAG = "1"       # 1 cyc/s = 250 um/s
DSI_THR = 0.3
DSP_THR = 0.05


def speed_tag(speed):
    return f"{speed:g}".replace(".", "p")


def stars(q):
    return "n.s." if q >= 0.05 else "*" if q >= 0.01 else "**" if q >= 0.001 else "***"


def fdr_bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(q, 1)
    return out


def setup_style():
    mpl.rcParams.update({
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
        "savefig.dpi": 300, "savefig.bbox": "tight",
    })


def load():
    d = scipy.io.loadmat(config.DATASET_PATH, simplify_cells=True)
    return pd.DataFrame(d["cells"]), d["stimulus"]


def retina_dsi(cells, speeds):
    """Long table: one row per retina x speed with the mean DSI of its DS cells (fixed cohort)."""
    dsi_sel, dsp_sel = cells[f"dsi_{SEL_SPEED_TAG}"], cells[f"dsp_{SEL_SPEED_TAG}"]
    cohort = cells[(dsp_sel < DSP_THR) & (dsi_sel > DSI_THR) & np.isfinite(dsi_sel) & np.isfinite(dsp_sel)]
    rows = []
    for (g, r), sub in cohort.groupby(["genotype", "retina_id"], sort=False):
        for s in speeds:
            v = sub[f"dsi_{speed_tag(s)}"]
            v = v[np.isfinite(v)]
            rows.append({"genotype": g, "retina_id": r, "n_fovs": sub["fov_id"].nunique(), "n_ds_cells": len(sub),
                         "speed_cyc_per_s": s, "mean_dsi": v.mean(), "n_cells_with_dsi": len(v)})
    return cohort, pd.DataFrame(rows)


def main():
    setup_style()
    cells, stim = load()
    speeds = np.atleast_1d(stim["speeds_cyc_per_s"]).astype(float)
    speeds_um = np.atleast_1d(stim["speeds_um_per_s"]).astype(float)
    cohort, ret = retina_dsi(cells, speeds)
    ret["speed_um_per_s"] = ret["speed_cyc_per_s"].map(dict(zip(speeds, speeds_um)))

    rows, pvals = [], []
    for s, s_um in zip(speeds, speeds_um):
        at = ret[ret["speed_cyc_per_s"] == s]
        wt, ko = (at.loc[at["genotype"] == g, "mean_dsi"].dropna() for g in GENOTYPES)
        r = mannwhitneyu(wt, ko, alternative="two-sided", method="auto")
        pvals.append(r.pvalue)
        rows.append({"panel": "6a", "speed_um_per_s": s_um, "speed_cyc_per_s": s,
                     "test": "Wilcoxon rank-sum, retina means; BH FDR over 4 speeds",
                     "n": f"WT {len(wt)} retinas, KO {len(ko)} retinas",
                     "WT mean": wt.mean(), "WT SEM": wt.std(ddof=1) / np.sqrt(len(wt)),
                     "KO mean": ko.mean(), "KO SEM": ko.std(ddof=1) / np.sqrt(len(ko)),
                     "statistic": r.statistic, "p": r.pvalue})
    stats = pd.DataFrame(rows)
    stats["q_FDR"] = fdr_bh(pvals)

    fig, ax = plt.subplots(figsize=(2.0, 1.9))
    for g in GENOTYPES:
        sub = ret[ret["genotype"] == g]
        for _, r in sub.groupby("retina_id", sort=False):
            ax.plot(r["speed_um_per_s"], r["mean_dsi"], color=COLORS[g], alpha=0.15, lw=0.6)
        m = stats[f"{g} mean"].to_numpy()
        e = stats[f"{g} SEM"].to_numpy()
        n_ret = sub["retina_id"].nunique()
        n_cells = cohort[cohort["genotype"] == g].shape[0]
        ax.errorbar(speeds_um, m, e, color=COLORS[g], lw=1.2, marker="o", ms=2.5, capsize=2,
                    label=f"{g} ({n_ret} retinas, {n_cells} cells)")
    top = ret["mean_dsi"].max()
    for s_um, q in zip(speeds_um, stats["q_FDR"]):
        y = max(stats.loc[stats["speed_um_per_s"] == s_um, ["WT mean", "KO mean"]].max()) + 0.04
        ax.text(s_um, min(y, top + 0.02), stars(q), ha="center", va="bottom", fontsize=7)
    ax.set_xticks(speeds_um, [f"{s:g}" for s in speeds_um], fontsize=6)
    ax.set_xlabel("Grating speed (µm/s)")
    ax.set_ylabel("Average DSI per retina")
    ax.legend(frameon=False, fontsize=5.5, loc="lower left")

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.OUTPUT_DIR / "fig6a_dsi_speed.pdf")
    ret.to_csv(config.OUTPUT_DIR / "fig6a_source_data.csv", index=False)
    stats.to_csv(config.OUTPUT_DIR / "fig6a_stats.csv", index=False)
    print(f"DS cohort @ 250 um/s: WT {(cohort.genotype == 'WT').sum()} / {(cells.genotype == 'WT').sum()} cells, "
          f"KO {(cohort.genotype == 'KO').sum()} / {(cells.genotype == 'KO').sum()} cells")
    with pd.option_context("display.width", 200):
        print(stats.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
