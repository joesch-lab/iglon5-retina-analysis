"""Figure 4e-i, l-m: direction selectivity of RGCs, WT vs Iglon5 KO (moving bar, 500 um/s, 8 directions).

DSGC: DSI > 0.3 and shuffle p < 0.05.
e, f: example recordings (WT 20231222-162812, KO 20240618-130729): ON-OFF DSGCs on the mean image with their
      PD, example responses, and PD-aligned responses of the ON-OFF DSGCs grouped by PD (k-means, display only).
g: PD of the ON-OFF DSGCs of the example recording in retinal coordinates (unit vectors, as fig1_scripts.m), coloured
   by PD group (nasal / dorsal / temporal / ventral: k-means on PD, seeded).
h: DSI per PD group (aligned recordings), groups = nearest cardinal direction of the PD as assign_cardinal in
   fig_dsi_aligned_permutation_control.m; permutation test per group (10,000 label shuffles within the group,
   downsampled to equal n); Benjamini-Hochberg over the four groups (stars use the adjusted p; the raw p is in the
   table; the same test on the k-means groups of g is in the table as well).
i: cumulative distribution of DSI of all cells with shuffle p < 0.05 (no DSI threshold); two-sample KS test (cells).
   Inset: mean DSI per retina; Mann-Whitney U (exact, as MATLAB ranksum).
l: % DSGCs (classified ON or ON-OFF) of all cells per retina; m: % ON-OFF and % ON of DSGCs; Mann-Whitney U on retinas.
Reproduces fig1_scripts.m, fig_dsi_aligned_scripts.m, figure1_DSI_distribution.m, fig_DSI_boxplot_num_neurons.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import ds, plots, stats  # noqa: E402
from common import style  # noqa: E402

OUT = config.OUTPUT_DIR
rows_stats = []


def add_stat(**kw):
    rows_stats.append(kw)


# ---------------------------------------------------------------------------- e, f

def example_recording(cells, ex, g):
    rec = cells[(cells["genotype"] == g) & (cells["recording_id"] == ex["recording_id"])]
    ds_roi = np.atleast_1d(ex["ds_roi"]).astype(int) - 1
    onoff_roi = np.atleast_1d(ex["on_off_roi"]).astype(int) - 1
    theta_ds = rec["theta"].to_numpy()[ds_roi]
    grp_ds = plots.pd_kmeans_groups(theta_ds)
    is_onoff = np.isin(ds_roi, onoff_roi)
    cols = style.matlab_lines(4)

    fig, ax = plt.subplots(figsize=(2.4, 2.4))
    img = np.asarray(ex["mean_image"], float)
    lo, hi = np.percentile(img, [1, 99.5])
    ax.imshow(np.clip((img - lo) / (hi - lo), 0, 1), cmap="gray")
    cen = np.asarray(ex["centroids"], float)[ds_roi][is_onoff]
    th = theta_ds[is_onoff]
    for k in range(4):
        m = grp_ds[is_onoff] == k
        ax.quiver(cen[m, 0], cen[m, 1], np.cos(th[m]), np.sin(th[m]), color=cols[k], angles="xy",
                  scale_units="xy", scale=1 / 40, width=0.006)
    ax.set_axis_off()
    ax.set_title(f"{g} {ex['recording_id']}: ON-OFF DSGCs (n = {is_onoff.sum()})", fontsize=6)
    fig.savefig(OUT / f"fig4e_example_fov_{g}.pdf")
    plt.close(fig)

    # f: PD-aligned responses of the ON-OFF DSGCs, grouped by PD
    act = np.asarray(ex["on_off_activity"], float)
    grp_onoff = grp_ds[is_onoff]
    order = np.argsort(grp_onoff, kind="stable")
    fig, ax = plt.subplots(figsize=(2.6, 1.6))
    ax.imshow(act[order], aspect="auto", cmap="gray_r", vmin=0, vmax=1, interpolation="nearest")
    for b in np.flatnonzero(np.diff(grp_onoff[order])) + 1:
        ax.axhline(b - 0.5, color="k", lw=0.5)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"{g}: ON-OFF DSGCs, PD-aligned (n = {len(act)})", fontsize=6, color=style.COLORS[g])
    fig.savefig(OUT / f"fig4f_example_raster_{g}.pdf")
    plt.close(fig)


def example_traces(ex):
    """Fig 4e top: candidate example cells of fig1_scripts.m (n_neu = 9, 2, 5, 8): dF/F per direction."""
    dff = np.asarray(ex["trace_dff"], float)        # cell x repeat x direction x frame
    fig, axes = plt.subplots(len(dff), 1, figsize=(4.2, 1.0 * len(dff)), sharex=True)
    for ax, d in zip(axes, dff):
        d = (d - d.min()) / (d.max() - d.min())
        n_rep, n_dir, n_fr = d.shape
        gap = 20
        for k in range(n_dir):
            x = k * (n_fr + gap) + np.arange(n_fr)
            ax.plot(x, d[:, k].T, color="0.7", lw=0.4)
            ax.plot(x, d[:, k].mean(axis=0), color="k", lw=0.8)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
    axes[-1].set_xlabel("frames (10 Hz), directions 0-315°")
    fig.suptitle("Fig 4e candidate example ON-OFF DSGCs (WT)", fontsize=7)
    fig.savefig(OUT / "fig4e_example_traces_candidates.pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------- g, h

def pd_polar(cells, rec, g, fname):
    """Fig 4g: ON-OFF DSGCs of the example recording; PD vector in retinal coordinates, coloured by PD group."""
    sub = cells[(cells["genotype"] == g) & (cells["recording_id"] == rec) & cells["is_ds"]
                & (cells["ds_type"] == "ON-OFF")]
    fig = plt.figure(figsize=(1.8, 1.8))
    ax = fig.add_subplot(projection="polar")
    for t, r, grp in zip(ds.angle_ret(sub), np.hypot(sub["u_ret"], sub["v_ret"]), sub["pd_group"]):
        ax.plot([t, t], [0, r], color=ds.GROUP_COLORS[int(grp)], lw=1.2)
    ax.set_rlim(0, 1)
    ax.set_rticks([])
    ax.set_xticks(np.deg2rad([0, 90, 180, 270]), ["N", "D", "T", "V"])
    ax.grid(False)
    ax.set_title(f"{g} {rec} (n = {len(sub)})", fontsize=6, color=style.COLORS[g])
    fig.savefig(OUT / fname)
    plt.close(fig)
    return sub[["genotype", "recording_id", "roi", "dsi", "pd_group", "u_ret", "v_ret"]]


def dsi_by_group(al):
    al = al.assign(cardinal=ds.cardinal_group(ds.angle_ret(al)))
    fig, ax = plt.subplots(figsize=(3.2, 1.9))
    cols = (("cardinal", "nearest cardinal direction"), ("pd_group", "k-means groups"))
    res = {}
    for col, _ in cols:
        for grp in range(1, 5):
            v = {g: al.loc[(al["genotype"] == g) & (al[col] == grp), "dsi"] for g in style.GENOTYPES}
            res[col, grp] = (v, *ds.permutation_test(v["WT"], v["KO"]))
    # Benjamini-Hochberg over the four PD groups, separately for each way of grouping
    q = {}
    for col, _ in cols:
        q.update(zip(((col, grp) for grp in range(1, 5)), stats.fdr_bh([res[col, grp][2] for grp in range(1, 5)])))
    for grp in range(1, 5):
        for col, label in cols:
            v, diff, p = res[col, grp]
            add_stat(panel="4h", comparison=f"DSI, {ds.GROUPS[grp]} DSGCs ({label})",
                     test="permutation test (10,000 label shuffles within the group, downsampled to equal n); "
                          "BH over the 4 groups",
                     n=f"WT {len(v['WT'])} cells, KO {len(v['KO'])} cells", WT=v["WT"].mean(), KO=v["KO"].mean(),
                     statistic=diff, p=p, p_corrected=q[col, grp])
            if col == "cardinal":
                for k, g in enumerate(style.GENOTYPES):
                    plots.violin(ax, v[g], grp + (k - 0.5) * 0.4, ds.GROUP_COLORS[grp])
                plots.sig_bar(ax, grp - 0.2, grp + 0.2, 0.95, q[col, grp])
    ax.set_xticks(range(1, 5), [ds.GROUPS[k] for k in range(1, 5)])
    ax.set_ylim(0.2, 1.05)
    ax.set_ylabel("DSI")
    ax.set_title("left WT, right KO", fontsize=6)
    fig.savefig(OUT / "fig4h_dsi_by_pd_group.pdf")
    plt.close(fig)
    return al


# ---------------------------------------------------------------------------- i, l, m

def dsi_cdf(cells):
    psig = cells[cells["dsp"] < 0.05]
    fig, ax = plt.subplots(figsize=(2.2, 2.0))
    for g in style.GENOTYPES:
        v = np.sort(psig.loc[psig["genotype"] == g, "dsi"].to_numpy())
        ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=style.COLORS[g], lw=1,
                label=f"{g} (n = {len(v)})")
    d, p = ds.kstest2(*(psig.loc[psig["genotype"] == g, "dsi"] for g in style.GENOTYPES))
    add_stat(panel="4i", comparison="DSI distribution, cells with p < 0.05", test="two-sample KS (cells)",
             n=", ".join(f"{g} {(psig.genotype == g).sum()} cells" for g in style.GENOTYPES),
             WT=psig.loc[psig.genotype == "WT", "dsi"].mean(), KO=psig.loc[psig.genotype == "KO", "dsi"].mean(),
             statistic=d, p=p, p_corrected=np.nan)
    ax.text(0.08, 0.9, f"KS {stats.stars(p)}", fontsize=7, transform=ax.transAxes)
    ax.set_xlim(0, 1)
    ax.set_xlabel("DSI")
    ax.set_ylabel("Cumulative probability")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    ins = ax.inset_axes([0.62, 0.38, 0.35, 0.4])
    ret = psig.groupby(["genotype", "retina_id"], as_index=False)["dsi"].mean()
    vals = {g: ret.loc[ret.genotype == g, "dsi"].to_numpy() for g in style.GENOTYPES}
    plots.box_points(ins, vals, "")
    ins.set_title("Mean DSI per retina", fontsize=5)
    ins.tick_params(labelsize=5)
    w, p_r = stats.ranksum(vals["WT"], vals["KO"])
    plots.sig_bar(ins, 0, 1, max(map(max, vals.values())) * 1.03, p_r)
    add_stat(panel="4i inset", comparison="mean DSI per retina (p < 0.05 cells)", test="Mann-Whitney U (exact), retinas",
             n=f"WT {len(vals['WT'])} retinas, KO {len(vals['KO'])} retinas", WT=vals["WT"].mean(), KO=vals["KO"].mean(),
             statistic=w, p=p_r, p_corrected=np.nan)
    fig.savefig(OUT / "fig4i_dsi_cdf.pdf")
    plt.close(fig)
    ret.to_csv(OUT / "fig4i_inset_source_data.csv", index=False)


def percentages(cells):
    pr = ds.percent_per_retina(cells)
    pr.to_csv(OUT / "fig4lm_source_data.csv", index=False)
    panels = [("4l", "pct_ds_of_all", "% DS cells / total cells"),
              ("4m", "pct_onoff_of_ds", "% ON-OFF cells / DS cells"),
              ("4m", "pct_on_of_ds", "% ON cells / DS cells")]
    fig, axes = plt.subplots(1, 3, figsize=(4.2, 1.8))
    for ax, (panel, col, label) in zip(axes, panels):
        vals = {g: pr.loc[pr.genotype == g, col].to_numpy() for g in style.GENOTYPES}
        plots.box_points(ax, vals, label)
        w, p = stats.ranksum(vals["WT"], vals["KO"])
        plots.sig_bar(ax, 0, 1, max(map(max, vals.values())) * 1.05, p)
        add_stat(panel=panel, comparison=label, test="Mann-Whitney U (exact), retinas",
                 n=f"WT {len(vals['WT'])} retinas, KO {len(vals['KO'])} retinas", WT=vals["WT"].mean(),
                 KO=vals["KO"].mean(), statistic=w, p=p, p_corrected=np.nan)
    fig.tight_layout()
    fig.savefig(OUT / "fig4lm_ds_fractions.pdf")
    plt.close(fig)


def main():
    style.setup()
    OUT.mkdir(parents=True, exist_ok=True)
    cells, maps, ex = ds.load(config.DS_PATH)
    for g in style.GENOTYPES:
        example_recording(cells, ex[g], g)
    example_traces(ex["WT"])
    al = cells[cells["is_ds"] & cells["aligned"]]
    polar = [pd_polar(cells, ex[g]["recording_id"], g, f"fig4g_pd_polar_{g}.pdf") for g in style.GENOTYPES]
    pd.concat(polar).to_csv(OUT / "fig4g_source_data.csv", index=False)
    al = dsi_by_group(al)
    dsi_cdf(cells)
    percentages(cells)
    st = pd.DataFrame(rows_stats)
    st.to_csv(OUT / "fig4_ds_stats.csv", index=False)
    al[["genotype", "recording_id", "retina_id", "roi", "dsi", "dsp", "pd_group", "cardinal", "ds_type", "x_ret",
        "y_ret", "u_ret", "v_ret"]].to_csv(OUT / "fig4h_source_data.csv", index=False)
    with pd.option_context("display.width", 220, "display.max_colwidth", 45):
        print(st.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
