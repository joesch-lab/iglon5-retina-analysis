"""Extended Data Figure 14: gabazine abolishes direction selectivity and the asymmetric RF surround.

Same ROIs imaged before (control) and after gabazine (ROIMatchPub matching).
a: example FOV (WT retina2), moving-bar responses of DS cells grouped by control PD; PD vectors (length = DSI)
b: DSI of the same cells, control vs gabazine (example FOV)
c: PD-aligned average spatial RF and RF profile along the PD axis (WT, all retinas)
d: RF centre size and relative surround strength (surround/centre)
e: ND vs PD surround strength

DS cells: DSI > 0.3 and DSp < 0.05 in the control recording.
c-e: WT ON-OFF DS cells with RF SNR > 15 dB in both recordings.
Cells are selected in build_dataset.m (flags in_panels_ab / in_panels_cde in the dataset).
Statistics: two-sided Wilcoxon signed-rank on paired cells (as MATLAB signrank).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
import pandas as pd
from scipy.cluster.vq import kmeans2

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import analysis  # noqa: E402
from common import style  # noqa: E402

EXAMPLE_RETINA = "WT retina2"
N_PD_GROUPS = 4
SESSIONS = {"control": "control", "gabazine": "gabazine"}
SESSION_COLORS = {"control": style.CONTROL_COLOR, "gabazine": style.GABAZINE_COLOR}


def stars(p):
    return "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"


def pd_groups(theta, seed=0):
    """k-means (k = 4) on control PD unit vectors, as in test_example_rf.m. Groups are labelled by
    the cardinal direction nearest to their centroid (0 right, 1 up, 2 left, 3 down)."""
    xy = np.column_stack([np.cos(theta), np.sin(theta)])
    centroids, labels = kmeans2(xy, N_PD_GROUPS, minit="++", seed=seed)
    centroid_angle = np.arctan2(centroids[:, 1], centroids[:, 0])
    cardinal = np.round(np.mod(centroid_angle, 2 * np.pi) / (np.pi / 2)).astype(int) % 4
    return cardinal[labels]


# ---------------------------------------------------------------------------- panel a, b

def plot_example(cells, maps, frame_rate_hz):
    ex = cells[cells["in_panels_ab"]].copy()
    ex["pd_group"] = pd_groups(ex["theta_control"].to_numpy())
    group_order = [0, 1, 3, 2]   # rows: right, up, down, left (as in the published panel)
    ex["row_order"] = ex["pd_group"].map({g: k for k, g in enumerate(group_order)})
    ex = ex.sort_values(["row_order", "theta_control"], kind="stable")

    fig = plt.figure(figsize=(3.6, 3.0))
    gs = fig.add_gridspec(2, 4, width_ratios=[0.05, 1, 0.12, 0.8], wspace=0.06, hspace=0.25)
    n = len(ex)
    for row, (session, label) in enumerate(SESSIONS.items()):
        by_dir = maps[f"bar_{session}"][ex.index.to_numpy()]               # [cell x direction x frame]
        n_t = int(np.isfinite(by_dir[0, 0]).sum())                         # 119 or 120 frames per direction
        bars = by_dir[:, :, :n_t].reshape(n, -1)                           # directions concatenated
        ax_g = fig.add_subplot(gs[row, 0])
        ax_g.imshow(ex["pd_group"].to_numpy()[:, None], aspect="auto", interpolation="nearest",
                    cmap=ListedColormap(style.PD_GROUP_COLORS), vmin=-0.5, vmax=3.5)
        ax_g.axis("off")
        ax = fig.add_subplot(gs[row, 1])
        im = ax.imshow(bars, aspect="auto", cmap="gray_r", vmin=0, vmax=1, interpolation="nearest")
        ax.set_title(label, fontsize=8, pad=2)
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        # scale bars: 10 cells; 10 s under the bottom raster
        x1 = bars.shape[1]
        ax.plot([x1 + 10, x1 + 10], [n - 10, n], color="k", lw=1, clip_on=False)
        ax.text(x1 + 25, n - 5, "10 DSGCs", rotation=90, va="center", ha="left", fontsize=6)
        if row == 1:
            ax.plot([x1 - 10 * frame_rate_hz, x1], [n + 3, n + 3], color="k", lw=1, clip_on=False)
            ax.text(x1 - 5 * frame_rate_hz, n + 6, "10 s", ha="center", va="top", fontsize=6)

        pax = fig.add_subplot(gs[row, 3], projection="polar")
        for g, th, dsi in zip(ex["pd_group"], ex["theta_control"], ex[f"dsi_{session}"]):
            pax.plot([th, th], [0, max(dsi, 0)], color=style.PD_GROUP_COLORS[g], lw=0.8)
        pax.set_rlim(0, 1)
        pax.set_rticks([0.5, 1])
        pax.set_yticklabels(["0.5", "DSI=1"], fontsize=6)
        pax.set_xticks([])
        pax.grid(color="0.8", lw=0.6)
        pax.spines["polar"].set_color("0.8")
    spacer = fig.add_subplot(gs[:, 2])
    spacer.axis("off")
    cax = spacer.inset_axes([0.55, 0.42, 0.25, 0.16])
    fig.colorbar(im, cax=cax, ticks=[0, 1])
    cax.set_ylabel("norm. activity", fontsize=6)
    return fig, ex


def plot_dsi(ex, stats_row):
    fig, ax = plt.subplots(figsize=(1.3, 1.9))
    b, a = ex["dsi_control"].to_numpy(), ex["dsi_gabazine"].to_numpy()
    for yb, ya in zip(b, a):
        ax.plot([0, 1], [yb, ya], color="0.65", lw=0.5)
    ax.scatter(np.zeros_like(b), b, s=3, color="0.3", zorder=3, linewidths=0)
    ax.scatter(np.ones_like(a), a, s=3, color="0.3", zorder=3, linewidths=0)
    ax.plot([0, 1], [b.mean(), a.mean()], "kD--", ms=4, lw=1.2, zorder=4)
    ax.axhline(analysis.DSI_THR, color="k", ls=":", lw=0.6)
    ax.text(1.05, analysis.DSI_THR + 0.01, "DSI=0.3", fontsize=6, va="bottom", ha="right")
    ax.set_xlim(-0.4, 1.4)
    ax.set_ylim(-0.2, 1)
    ax.set_xticks([0, 1], list(SESSIONS.values()))
    ax.set_ylabel("DSI")
    ax.plot([0.2, 0.8], [0.9, 0.9], color="k", lw=0.8)
    ax.text(0.5, 0.91, stars(stats_row["p"]), ha="center", va="bottom")
    return fig


# ---------------------------------------------------------------------------- panel c

def plot_average_rf(avg_maps, profiles):
    fig = plt.figure(figsize=(3.2, 1.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.5], wspace=0.45, hspace=0.15)
    for row, session in enumerate(SESSIONS):
        ax = fig.add_subplot(gs[row, 0])
        im = ax.imshow(avg_maps[session], cmap="RdBu_r", vmin=-0.3, vmax=0.3, interpolation="nearest")
        c = (avg_maps[session].shape[1] - 1) / 2
        ax.annotate("", xy=(c + 25, c), xytext=(c, c), arrowprops=dict(arrowstyle="->", lw=0.8))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.text(3, 10, SESSIONS[session], fontsize=7)
    cax = fig.add_axes([0.07, 0.35, 0.012, 0.3])
    fig.colorbar(im, cax=cax, ticks=[-0.3, 0.3])
    cax.yaxis.set_ticks_position("left")

    ax = fig.add_subplot(gs[:, 1])
    for session in SESSIONS:
        prof = profiles[session]
        x_um = (np.arange(prof.shape[0]) - analysis.TROUGH_IDX) * analysis.PIXEL_UM
        ax.plot(x_um, prof.mean(axis=1), color=SESSION_COLORS[session], lw=1.2,
                label=f"{SESSIONS[session]} (n = {prof.shape[1]})")
    ax.set_xlim(-500, 500)
    ax.set_yticks([-1, -0.4, 0, 0.4])
    ax.set_xlabel("Cross-section (µm)")
    ax.set_ylabel("Average normalized intensity")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    return fig


# ---------------------------------------------------------------------------- panel d, e

def paired_lines(ax, b, a, ylim, ylabel, p):
    for yb, ya in zip(b, a):
        ax.plot([0, 1], [yb, ya], color="0.75", lw=0.3, alpha=0.7)
    ax.scatter(np.zeros_like(b), b, s=2, color="0.6", zorder=3, linewidths=0)
    ax.scatter(np.ones_like(a), a, s=2, color="0.6", zorder=3, linewidths=0)
    ax.plot([0, 1], [np.mean(b), np.mean(a)], "ko-", ms=4, lw=1.2, zorder=4)
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(*ylim)
    ax.set_xticks([0, 1], list(SESSIONS.values()))
    ax.set_ylabel(ylabel)
    top = ylim[1] * 0.92
    ax.plot([0.2, 0.8], [top, top], color="k", lw=0.8)
    ax.text(0.5, top, stars(p), ha="center", va="bottom")


def plot_pd_nd(nd, pd_, p_text):
    fig, ax = plt.subplots(figsize=(1.9, 1.9))
    for session in SESSIONS:
        x, y = nd[session], pd_[session]
        col = SESSION_COLORS[session]
        ax.scatter(x, y, s=4, color=col, alpha=0.3, linewidths=0, label=SESSIONS[session])
        mx, my, sx, sy = x.mean(), y.mean(), x.std(ddof=1), y.std(ddof=1)
        ax.plot([mx - sx, mx + sx], [my, my], color=col, lw=1.2)
        ax.plot([mx, mx], [my - sy, my + sy], color=col, lw=1.2)
        ax.plot(mx, my, "o", color=col, ms=3)
    ax.plot([-0.5, 2], [-0.5, 2], "k--", lw=0.8)
    ax.set_xlim(-0.5, 2)
    ax.set_ylim(-0.5, 2)
    ax.set_xlabel("ND relative surround strength")
    ax.set_ylabel("PD relative surround strength")
    ax.legend(frameon=False, loc="upper left", fontsize=6, markerscale=2)
    ax.text(1.95, -0.45, p_text, ha="right", va="bottom", fontsize=6)
    return fig


# ---------------------------------------------------------------------------- main

def stat(panel, comparison, b, a, unit):
    n, w, p = analysis.signrank(b, a)
    return {"panel": panel, "comparison": comparison, "test": "Wilcoxon signed-rank, two-sided",
            "n": f"{n} {unit}", "control mean": np.mean(b), "gabazine mean": np.mean(a), "statistic": w, "p": p}


def main():
    style.setup()
    cells, maps, fovs, _ = analysis.load(config.DATASET_PATH)
    frame_rate_hz = 1000 / fovs.loc[fovs["retina"] == EXAMPLE_RETINA, "exposure_ms"].item()
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []

    # a, b: example FOV
    fig_a, ex = plot_example(cells, maps, frame_rate_hz)
    fig_a.savefig(config.OUTPUT_DIR / "ed14a_example_fov.pdf")
    rows.append(stat("ED14b", f"DSI, {EXAMPLE_RETINA}", ex["dsi_control"], ex["dsi_gabazine"], "DS cells"))
    plot_dsi(ex, rows[-1]).savefig(config.OUTPUT_DIR / "ed14b_dsi.pdf")
    ex[["retina", "roi_control", "roi_gabazine", "pd_group", "theta_control", "dsi_control", "dsi_gabazine",
        "dsp_control", "dsp_gabazine"]].to_csv(config.OUTPUT_DIR / "ed14ab_source_data.csv", index=False)

    # c-e: WT ON-OFF DS cells, all retinas
    sel = cells[cells["in_panels_cde"]]
    ok = sel["centre_ok"]
    avg_maps, profiles, nd, pd_, kept = {}, {}, {}, {}, {}
    for session in SESSIONS:
        aligned = maps[f"rf_{session}_pd"][sel.index.to_numpy()].astype(float)
        avg_maps[session] = aligned.mean(axis=0)
        profiles[session], kept[session] = analysis.shifted_profiles(aligned, sel.loc[ok, f"surround_ratio_{session}"].max())
        nd[session], pd_[session] = analysis.surround_pd_nd(profiles[session])
    plot_average_rf(avg_maps, profiles).savefig(config.OUTPUT_DIR / "ed14c_average_rf.pdf")

    d = sel[ok]
    pixel_mm2 = (analysis.PIXEL_UM / 1000) ** 2
    cent_b, cent_a = d["centre_px_control"] * pixel_mm2, d["centre_px_gabazine"] * pixel_mm2
    sur_b, sur_a = d["surround_ratio_control"], d["surround_ratio_gabazine"]
    n_ret = d["retina"].nunique()
    rows.append(stat("ED14d", "RF centre size (mm2)", cent_b, cent_a, f"cells, {n_ret} WT retinas"))
    rows.append(stat("ED14d", "relative surround strength", sur_b, sur_a, f"cells, {n_ret} WT retinas"))
    fig, axes = plt.subplots(1, 2, figsize=(3.0, 1.9))
    paired_lines(axes[0], cent_b, cent_a, (0, 0.22), "Centre size (mm$^2$)", rows[-2]["p"])
    paired_lines(axes[1], sur_b, sur_a, (0, 4.2), "Relative surround strength", rows[-1]["p"])
    fig.tight_layout()
    fig.savefig(config.OUTPUT_DIR / "ed14d_centre_surround.pdf")

    # e: cells with a valid profile in both recordings, paired
    common, ib, ia = np.intersect1d(kept["control"], kept["gabazine"], return_indices=True)
    rows.append(stat("ED14e", "ND surround strength", nd["control"][ib], nd["gabazine"][ia], "cells"))
    rows.append(stat("ED14e", "PD surround strength", pd_["control"][ib], pd_["gabazine"][ia], "cells"))
    p_text = f"control vs gabazine: ND {stars(rows[-2]['p'])}, PD {stars(rows[-1]['p'])}"
    plot_pd_nd(nd, pd_, p_text).savefig(config.OUTPUT_DIR / "ed14e_pd_nd_surround.pdf")

    source = sel[["retina", "roi_control", "roi_gabazine", "dsi_control", "theta_control", "snr_control",
                  "snr_gabazine", "centre_px_control", "centre_px_gabazine", "surround_ratio_control",
                  "surround_ratio_gabazine"]].reset_index(drop=True)
    source["centre_ok"] = ok.to_numpy()
    for session in SESSIONS:
        source[f"nd_surround_{session}"] = np.nan
        source[f"pd_surround_{session}"] = np.nan
        source.loc[kept[session], f"nd_surround_{session}"] = nd[session]
        source.loc[kept[session], f"pd_surround_{session}"] = pd_[session]
    source.to_csv(config.OUTPUT_DIR / "ed14cde_source_data.csv", index=False)

    stats = pd.DataFrame(rows)
    stats.to_csv(config.OUTPUT_DIR / "ed14_stats.csv", index=False)
    print(f"c-e: {len(sel)} WT ON-OFF DS cells from {sel['retina'].nunique()} retinas; "
          f"profiles control n = {len(kept['control'])}, gabazine n = {len(kept['gabazine'])}, paired n = {len(common)}")
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
