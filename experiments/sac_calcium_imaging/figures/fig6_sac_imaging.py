"""Figure 6 c-i: receptive fields and chirp responses of ON SACs, WT vs Iglon5 KO.

c: average spatial RF of ON SACs; radial RF profile per cell and mean
d: RF centre size (gaussian-fit centre mask), one point per cell
e: chirp responses (normalised), one row per cell, sorted by the response at 20-25 s
f: average normalised chirp response, mean +- SEM across retinas
g: peak of the first ON response (dF/F), one point per cell, coloured by retina
h, i: mean normalised response in 4 bins of the amplitude- and frequency-modulated chirp, mean +- SEM across retinas

c-d: ON SACs with RF SNR > 15 dB.
e: ON SACs with RF SNR > 15 dB and chirp quality index > 0.4.  f-i: same, retinas with >= 5 such cells.
Statistics: d linear mixed model, centre size ~ genotype + (1 | FOV), REML, t-test with residual DF
(as MATLAB fitlme); g-i Wilcoxon rank-sum on retina means, h-i Benjamini-Hochberg within each epoch.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import t as t_dist

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import analysis as A  # noqa: E402
from common import style  # noqa: E402

REDBLUE = LinearSegmentedColormap.from_list("redblue", ["#2b3a8f", "white", "#d7191c"])
AMP_LABELS = ["0-25", "25-50", "50-75", "75-100"]
FREQ_LABELS = ["0-2", "2-4", "4-6", "6-8"]


def time_axis(n_frames, rate_hz):
    return np.arange(n_frames) / rate_hz


def stimulus_axes(fig, ax, stim):
    """Chirp stimulus trace under a time axis."""
    pos = ax.get_position()
    ax.xaxis.labelpad = 9                     # time label below the stimulus trace
    sax = fig.add_axes([pos.x0, pos.y0 - 0.055 - 0.08 * pos.height, pos.width, 0.08 * pos.height])
    w = stim["chirp_waveform"]
    sax.plot(np.arange(len(w)) / stim["chirp_waveform_rate_hz"], w, color="k", lw=0.4)
    sax.set_xlim(ax.get_xlim())
    sax.axis("off")
    return sax


# ---------------------------------------------------------------------------- c, d

def plot_rf(spatial, profiles, r_um):
    fig = plt.figure(figsize=(2.8, 2.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.1], wspace=0.5, hspace=0.3)
    for row, g in enumerate(style.GENOTYPES):
        ax = fig.add_subplot(gs[row, 0])
        im = ax.imshow(spatial[g].mean(axis=0), cmap="RdBu_r", vmin=-0.3, vmax=0.3, interpolation="nearest")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.text(4, 12, g, color=style.COLORS[g], fontsize=7)
        pax = fig.add_subplot(gs[row, 1])
        light = "0.75" if g == "WT" else "#e8b3b3"
        pax.plot(r_um, profiles[g].T, color=light, lw=0.3)
        pax.plot(r_um, profiles[g].mean(axis=0), color=style.COLORS[g], lw=1.2)
        pax.set_xlim(0, 400)
        pax.set_ylim(-0.5, 1)
        pax.set_ylabel("Normalized intensity")
        pax.text(390, 0.9, f"n = {len(profiles[g])}", ha="right", fontsize=6)
        if row == 1:
            pax.set_xlabel("Radius (µm)")
        else:
            pax.set_xticklabels([])
    cax = fig.add_axes([0.06, 0.38, 0.015, 0.22])
    fig.colorbar(im, cax=cax, ticks=[-0.3, 0.3])
    cax.yaxis.set_ticks_position("left")
    return fig


def beeswarm_x(y, width=0.35, n_bins=30):
    """Spread points horizontally within value bins (simple beeswarm)."""
    y = np.asarray(y)
    bins = np.linspace(y.min(), y.max(), n_bins + 1)
    idx = np.clip(np.digitize(y, bins) - 1, 0, n_bins - 1)
    x = np.zeros_like(y, dtype=float)
    for b in np.unique(idx):
        k = np.flatnonzero(idx == b)
        offsets = (np.arange(len(k)) - (len(k) - 1) / 2) * 0.035
        x[k] = np.clip(offsets, -width, width)
    return x


def plot_centre(df, p):
    fig, ax = plt.subplots(figsize=(1.5, 1.9))
    for k, g in enumerate(style.GENOTYPES):
        y = df.loc[df["genotype"] == g, "centre_mm2"].to_numpy()
        ax.scatter(k + beeswarm_x(y), y, s=6, color=style.COLORS[g], linewidths=0, zorder=3)
        ax.plot([k - 0.3, k + 0.3], [np.median(y)] * 2, color="0.5", lw=1, zorder=4)
    ax.set_xticks([0, 1], style.GENOTYPES)
    for tick, g in zip(ax.get_xticklabels(), style.GENOTYPES):
        tick.set_color(style.COLORS[g])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 0.15)
    ax.set_ylabel("SAC centre size (mm$^2$)")
    ax.plot([0, 1], [0.14, 0.14], color="k", lw=0.8)
    ax.text(0.5, 0.141, style.stars(p), ha="center", va="bottom")
    return fig


# ---------------------------------------------------------------------------- e, f

def plot_chirp(norm, heat_rows, use_rows, cells, stim):
    rate = stim["chirp_frame_rate_hz"]
    t = time_axis(norm.shape[1], rate)
    fig = plt.figure(figsize=(4.4, 2.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1], wspace=0.8, hspace=0.12)
    cnorm = TwoSlopeNorm(vmin=-0.4, vcenter=0, vmax=1)
    for row, g in enumerate(style.GENOTYPES):
        ax = fig.add_subplot(gs[row, 0])
        m = norm[heat_rows[g]]
        order = np.argsort(-np.nanmean(m[:, A.HEATMAP_SORT], axis=1), kind="stable")
        im = ax.imshow(m[order], aspect="auto", cmap=REDBLUE, norm=cnorm, interpolation="nearest",
                       extent=[t[0], t[-1] + 1 / rate, len(m), 0])
        ax.set_yticks([])
        ax.set_ylabel(f"{g}\n(n = {len(m)})", color=style.COLORS[g], rotation=0, ha="right", va="center")
        ax.plot([t[-1] + 1.3, t[-1] + 1.3], [0, 10], color="k", lw=1, clip_on=False)
        if row == 0:
            ax.set_xticks([])
            ax.text(t[-1] + 1.8, 5, "10 cells", fontsize=6, va="center")
        else:
            ax.set_xticks([0, 30])
            ax.set_xlabel("time (s)")
            heat_bottom = ax
    hpos = heat_bottom.get_position()
    cax = fig.add_axes([hpos.x1 + 0.025, hpos.y0 + 0.25 * hpos.height, 0.01, 0.5 * hpos.height])
    fig.colorbar(im, cax=cax, ticks=[-0.4, 1])
    cax.tick_params(labelsize=6)
    cax.set_ylabel("norm. activity", fontsize=6)

    ax = fig.add_subplot(gs[:, 1])
    for g in style.GENOTYPES:
        rows = use_rows[g]
        per_retina = pd.DataFrame(norm[rows]).groupby(cells["retina_id"].to_numpy()[rows], sort=False).mean()
        mean = per_retina.mean(axis=0).to_numpy()
        sem = per_retina.std(axis=0, ddof=1).to_numpy() / np.sqrt(len(per_retina))
        ax.fill_between(t, mean - sem, mean + sem, color=style.COLORS[g], alpha=0.3, lw=0)
        ax.plot(t, mean, color=style.COLORS[g], lw=0.8, label=f"{g} ({len(per_retina)} retinas)")
    ax.set_xlim(0, 30)
    ax.set_xticks([0, 30])
    ax.set_xlabel("time (s)")
    ax.set_ylabel("Average norm. activity")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    stimulus_axes(fig, heat_bottom, stim)
    stimulus_axes(fig, ax, stim)
    return fig


# ---------------------------------------------------------------------------- g, h, i

def plot_peak(feat, p):
    fig, ax = plt.subplots(figsize=(1.6, 1.9))
    rng = np.random.default_rng(0)
    for k, g in enumerate(style.GENOTYPES):
        sub = feat[feat["genotype"] == g]
        ax.boxplot([sub["peak_on1"]], positions=[k], widths=0.5, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor="none", edgecolor="0.4", lw=0.8), medianprops=dict(color="0.4"),
                   whiskerprops=dict(color="0.4", lw=0.8), capprops=dict(color="0.4", lw=0.8))
        retinas = sub["retina_id"].unique()
        for j, r in enumerate(retinas):           # shades of the genotype colour, one per retina
            shade = 0.35 + 0.65 * (j + 1) / len(retinas)
            base = np.array([0, 0, 0]) if g == "WT" else np.array([144, 0, 0]) / 255
            col = base * shade + (0.15 * (1 - j / max(len(retinas) - 1, 1)) if g == "WT" else 0)
            y = sub.loc[sub["retina_id"] == r, "peak_on1"]
            ax.scatter(k + rng.uniform(-0.15, 0.15, len(y)), y, s=5, color=np.clip(col, 0, 1), alpha=0.7,
                       linewidths=0, zorder=3)
    ax.set_xticks([0, 1], style.GENOTYPES)
    for tick, g in zip(ax.get_xticklabels(), style.GENOTYPES):
        tick.set_color(style.COLORS[g])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 6.5)
    ax.set_ylabel("Peak 1 response (dF/F)")
    ax.plot([0, 1], [6.1, 6.1], color="k", lw=0.8)
    ax.text(0.5, 6.15, style.stars(p), ha="center", va="bottom")
    return fig


def plot_bins(retina_bins, q, labels, xlabel, title):
    fig, ax = plt.subplots(figsize=(1.8, 1.9))
    x = np.arange(len(labels))
    for g in style.GENOTYPES:
        m = retina_bins[g]
        ax.errorbar(x, m.mean(axis=0), m.std(axis=0, ddof=1) / np.sqrt(len(m)), color=style.COLORS[g],
                    lw=1, capsize=2, label=f"{g} ({len(m)} retinas)")
    top = max(retina_bins[g].mean(axis=0).max() for g in style.GENOTYPES)
    for b in x:
        ax.text(b, top + 0.06, style.stars(q[b]), ha="center", fontsize=7)
    ax.set_xticks(x, labels, fontsize=6)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Norm. activity")
    ax.set_ylim(0, 0.75)
    ax.set_title(title, fontsize=7)
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    return fig


# ---------------------------------------------------------------------------- main

def main():
    style.setup()
    cells, maps, fovs, stim = A.load(config.DATASET_PATH)
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows_stats = []

    # c, d: ON SACs with a good RF
    on_rf = A.good_rf(cells) & cells["is_on"]
    spatial, profiles = {}, {}
    for g in style.GENOTYPES:
        m = (on_rf & (cells["genotype"] == g)).to_numpy()
        spatial[g] = maps["rf_spatial"][m].astype(float)
        profiles[g], r_px = A.radial_profiles(spatial[g])
    plot_rf(spatial, profiles, r_px * A.PIXEL_UM).savefig(config.OUTPUT_DIR / "fig6c_average_rf.pdf")

    d = cells[on_rf & np.isfinite(cells["centre_px"])].copy()
    d["centre_mm2"] = d["centre_px"] * (A.PIXEL_UM / 1000) ** 2
    lmm = smf.mixedlm("centre_mm2 ~ C(genotype, Treatment('WT'))", d, groups=d["rec_id"]).fit(reml=True)
    name = [n for n in lmm.params.index if "genotype" in n][0]
    df_resid = len(d) - 2
    tval = lmm.params[name] / lmm.bse[name]
    p_lmm = 2 * t_dist.sf(abs(tval), df_resid)
    rows_stats.append({"panel": "6d", "comparison": "RF centre size (mm2), ON SACs",
                       "test": "LMM centre ~ genotype + (1|FOV), REML; t-test, residual DF",
                       "n": (f"WT {(d.genotype == 'WT').sum()} cells / {d[d.genotype == 'WT'].rec_id.nunique()} FOVs, "
                             f"KO {(d.genotype == 'KO').sum()} cells / {d[d.genotype == 'KO'].rec_id.nunique()} FOVs"),
                       "WT": d.loc[d.genotype == "WT", "centre_mm2"].mean(), "KO": d.loc[d.genotype == "KO", "centre_mm2"].mean(),
                       "statistic": tval, "p": p_lmm, "q_FDR": np.nan})
    plot_centre(d, p_lmm).savefig(config.OUTPUT_DIR / "fig6d_centre_size.pdf")

    # e-i: chirp, ON SACs with a good RF and QI > 0.4
    qi = A.quality_index(maps["chirp_rep"])
    raw = A.lag_corrected(cells, fovs, maps["chirp_rep"].astype(float).mean(axis=2))
    norm = A.lag_corrected(cells, fovs, maps["chirp_norm"].astype(float))
    sel = on_rf & (qi > A.QI_THR)
    use = A.retinas_with_min_cells(cells, sel)
    heat_rows = {g: np.flatnonzero(sel & (cells["genotype"] == g)) for g in style.GENOTYPES}
    use_rows = {g: np.flatnonzero(use & (cells["genotype"] == g)) for g in style.GENOTYPES}
    plot_chirp(norm, heat_rows, use_rows, cells, stim).savefig(config.OUTPUT_DIR / "fig6ef_chirp.pdf")

    u = np.flatnonzero(use)
    feat = cells.iloc[u][["genotype", "retina_id", "rec_id"]].reset_index(drop=True)
    feat["qi"] = qi[u]
    feat["peak_on1"] = [A.peak(raw[i], A.EPOCH_ON1) for i in u]
    amp = np.array([A.bin_means(norm[i], A.EPOCH_AMP) for i in u])
    freq = np.array([A.bin_means(norm[i], A.EPOCH_FREQ) for i in u])
    for b in range(A.N_BINS):
        feat[f"amp_bin{b + 1}"] = amp[:, b]
        feat[f"freq_bin{b + 1}"] = freq[:, b]
    feat.to_csv(config.OUTPUT_DIR / "fig6gi_source_data.csv", index=False)

    value_cols = ["peak_on1"] + [f"{e}_bin{b + 1}" for e in ("amp", "freq") for b in range(A.N_BINS)]
    ret = A.retina_means(feat, value_cols)
    ret.to_csv(config.OUTPUT_DIR / "fig6gi_retina_means.csv", index=False)
    n_ret = ret.groupby("genotype").size()
    n_txt = f"WT {n_ret['WT']} retinas ({(feat.genotype == 'WT').sum()} cells), KO {n_ret['KO']} retinas ({(feat.genotype == 'KO').sum()} cells)"

    def test(col):
        wt, ko = (ret.loc[ret.genotype == g, col] for g in style.GENOTYPES)
        r = A.ranksum(wt, ko)
        return r, wt.mean(), ko.mean()

    r, mwt, mko = test("peak_on1")
    rows_stats.append({"panel": "6g", "comparison": "peak 1 response (dF/F)", "test": "Wilcoxon rank-sum, retina means",
                       "n": n_txt, "WT": mwt, "KO": mko, "statistic": r.statistic, "p": r.pvalue, "q_FDR": np.nan})
    plot_peak(feat, r.pvalue).savefig(config.OUTPUT_DIR / "fig6g_peak1.pdf")

    for panel, epoch, labels, xlabel, title, fname in [
            ("6h", "amp", AMP_LABELS, "Contrast (%)", "Amplitude modulation", "fig6h_amplitude.pdf"),
            ("6i", "freq", FREQ_LABELS, "Frequency (Hz)", "Frequency modulation", "fig6i_frequency.pdf")]:
        res = [test(f"{epoch}_bin{b + 1}") for b in range(A.N_BINS)]
        q = A.fdr_bh([r.pvalue for r, _, _ in res])
        for b, ((r, mwt, mko), qb) in enumerate(zip(res, q)):
            rows_stats.append({"panel": panel, "comparison": f"{title}, bin {labels[b]}",
                               "test": "Wilcoxon rank-sum, retina means; BH FDR over 4 bins", "n": n_txt,
                               "WT": mwt, "KO": mko, "statistic": r.statistic, "p": r.pvalue, "q_FDR": qb})
        retina_bins = {g: ret.loc[ret.genotype == g, [f"{epoch}_bin{b + 1}" for b in range(A.N_BINS)]].to_numpy()
                       for g in style.GENOTYPES}
        plot_bins(retina_bins, q, labels, xlabel, title).savefig(config.OUTPUT_DIR / fname)

    pd.DataFrame({"genotype": d["genotype"], "rec_id": d["rec_id"], "retina_id": d["retina_id"],
                  "centre_mm2": d["centre_mm2"]}).to_csv(config.OUTPUT_DIR / "fig6d_source_data.csv", index=False)
    stats = pd.DataFrame(rows_stats)
    stats.to_csv(config.OUTPUT_DIR / "fig6_stats.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(stats.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
