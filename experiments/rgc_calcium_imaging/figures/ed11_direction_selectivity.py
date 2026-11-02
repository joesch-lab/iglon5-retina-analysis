"""Extended Data Figure 11a-m: DSGCs in retinal coordinates and their responses, WT vs Iglon5 KO.

DSGC: DSI > 0.3 and shuffle p < 0.05 (moving bar, 500 um/s). a-i use recordings aligned to retinal coordinates
(WT 15 recordings / 7 retinas, KO 23 recordings / 10 retinas: KO 20240509-174316 has no alignment).
a, d: positions of all imaged RGCs and DSGCs; b, e: PD (length = DSI) coloured by PD group; c, f: PD histogram.
g: fraction of each recording's DSGCs in each PD group; Mann-Whitney U per group on recordings (uncorrected).
h: DSI of ON and ON-OFF DSGCs; Mann-Whitney U, Bonferroni x2 (cells).  i: PD of ON DSGCs.
j, k: example ON-OFF DSGCs (dF/F per repeat and mean; directions centred on the PD) and their mean dF/F per direction.
l: mean dF/F at PD, +90, ND, -90 (PD-aligned) of all DSGCs; Mann-Whitney U per direction, Bonferroni x4 (cells).
m: (PD-ND)/(PD+ND) vs mean response over the 8 directions (normalised to the WT 95th percentile);
   LMM gain ~ DSI * genotype + (1 | retina), ML, t-tests with residual DF (as MATLAB fitlme).
Reproduces fig_dsi_aligned_scripts.m and not_norm_polarplot.m (retina_analysis_Matlab).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import t as t_dist

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import ds, plots, stats  # noqa: E402
from common import style  # noqa: E402

OUT = config.OUTPUT_DIR
FRAME_RATE = 10
rows_stats = []


def add_stat(**kw):
    rows_stats.append(kw)


def maps_abcf(cells, al):
    for g, (pa, pb, pc) in {"WT": "abc", "KO": "def"}.items():
        allc = cells[(cells["genotype"] == g) & cells["aligned"]]
        dsg = al[al["genotype"] == g]
        fig, ax = plt.subplots(figsize=(2.4, 2.4))
        ax.scatter(allc["x_ret"], allc["y_ret"], s=0.5, color="0.7", linewidths=0, label="RGCs")
        ax.scatter(dsg["x_ret"], dsg["y_ret"], s=0.8, color="k", linewidths=0, label="DSGCs")
        ax.axhline(0, color="k", ls="--", lw=0.6)
        ax.axvline(0, color="k", ls="--", lw=0.6)
        x0, y0 = allc["x_ret"].min(), allc["y_ret"].max()
        ax.plot([x0, x0 + 1000], [y0 + 150] * 2, color="k", lw=1)
        ax.text(x0 + 500, y0 + 250, "1 mm", ha="center", va="top", fontsize=6)
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(f"{g}: {len(allc)} RGCs, {len(dsg)} DSGCs, {allc.retina_id.nunique()} retinas", fontsize=6,
                     color=style.COLORS[g])
        ax.legend(frameon=False, fontsize=5, markerscale=4, loc="upper right")
        fig.savefig(OUT / f"ed11{pa}_map_{g}.pdf")
        plt.close(fig)

        fig = plt.figure(figsize=(1.8, 1.8))
        pax = fig.add_subplot(projection="polar")
        th = ds.angle_ret(dsg).to_numpy()
        for grp in range(1, 5):
            m = (dsg["pd_group"] == grp).to_numpy()
            for t, r in zip(th[m], dsg["dsi"].to_numpy()[m]):
                pax.plot([t, t], [0, r], color=ds.GROUP_COLORS[grp], lw=0.4, alpha=0.7)
        pax.set_rlim(0, 1)
        pax.set_rticks([0.4, 0.6, 0.8, 1.0], ["0.4", "0.6", "0.8", "DSI = 1"], fontsize=5)
        pax.set_xticks(np.deg2rad([0, 90, 180, 270]), ["Nasal", "Dorsal", "Temporal", "Ventral"], fontsize=6)
        pax.set_title(f"{g} (n = {len(dsg)})", fontsize=7, color=style.COLORS[g])
        fig.savefig(OUT / f"ed11{pb}_pd_polar_{g}.pdf")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(1.4, 2.4))
        deg = np.rad2deg(np.mod(th, 2 * np.pi))
        edges = np.arange(0, 361, 15)
        counts, _ = np.histogram(deg, edges)
        centres = edges[:-1] + 7.5
        bin_group = np.array([np.bincount(dsg["pd_group"].to_numpy()[(deg >= lo) & (deg < lo + 15)].astype(int),
                                          minlength=5)[1:].argmax() + 1 if c else 1 for lo, c in zip(edges[:-1], counts)])
        ax.barh(centres, counts, height=14, color=[ds.GROUP_COLORS[b] for b in bin_group])
        ax.set_ylim(0, 360)
        ax.set_yticks([0, 90, 180, 270, 360], ["N", "D", "T", "V", "N"])
        ax.set_xlabel("Count")
        ax.set_ylabel("Direction")
        ax.set_title(g, fontsize=7, color=style.COLORS[g])
        fig.savefig(OUT / f"ed11{pc}_pd_histogram_{g}.pdf")
        plt.close(fig)


def subtype_fractions(al):
    """g: fraction of each recording's DSGCs in each PD group (denominator = DSGCs of the recording)."""
    frac = (al.groupby(["genotype", "recording_id"])["pd_group"].value_counts(normalize=True)
              .unstack(fill_value=0).reindex(columns=range(1, 5), fill_value=0).reset_index())
    frac.columns = ["genotype", "recording_id"] + [ds.GROUPS[k] for k in range(1, 5)]
    frac.to_csv(OUT / "ed11g_source_data.csv", index=False)
    fig, ax = plt.subplots(figsize=(2.8, 1.9))
    rng = np.random.default_rng(0)
    for k in range(1, 5):
        name = ds.GROUPS[k]
        vals = {g: frac.loc[frac.genotype == g, name].to_numpy() for g in style.GENOTYPES}
        for j, g in enumerate(style.GENOTYPES):
            x = k + (j - 0.5) * 0.35
            ax.scatter(x + rng.uniform(-0.05, 0.05, len(vals[g])), vals[g], s=6, color=ds.GROUP_COLORS[k],
                       marker="o" if g == "WT" else "D", linewidths=0)
            ax.plot([x - 0.1, x + 0.1], [vals[g].mean()] * 2, color="k", lw=1)
        w, p = stats.ranksum(vals["WT"], vals["KO"])
        plots.sig_bar(ax, k - 0.18, k + 0.18, max(map(max, vals.values())) + 0.04, p)
        add_stat(panel="ED11g", comparison=f"fraction of DSGCs, {name}", test="Mann-Whitney U, recordings (uncorrected)",
                 n=f"WT {len(vals['WT'])} recordings, KO {len(vals['KO'])} recordings", WT=vals["WT"].mean(),
                 KO=vals["KO"].mean(), statistic=w, p=p, p_corrected=np.nan)
    ax.set_xticks(range(1, 5), [ds.GROUPS[k] for k in range(1, 5)])
    ax.set_ylabel("Relative fraction of DS subtypes")
    ax.set_title("circles WT, diamonds KO", fontsize=6)
    fig.savefig(OUT / "ed11g_subtype_fractions.pdf")
    plt.close(fig)


def on_onoff(al):
    fig, ax = plt.subplots(figsize=(2.4, 1.9))
    p_raw = []
    for k, typ in enumerate(["ON", "ON-OFF"]):
        vals = {g: al.loc[(al.genotype == g) & (al.ds_type == typ), "dsi"].to_numpy() for g in style.GENOTYPES}
        for j, g in enumerate(style.GENOTYPES):
            plots.violin(ax, vals[g], k + (j - 0.5) * 0.4, style.COLORS[g])
        w, p = stats.ranksum(vals["WT"], vals["KO"])
        p_raw.append(p)
        add_stat(panel="ED11h", comparison=f"DSI, {typ} DSGCs", test="Mann-Whitney U (cells), Bonferroni x2",
                 n=f"WT {len(vals['WT'])} cells, KO {len(vals['KO'])} cells", WT=vals["WT"].mean(),
                 KO=vals["KO"].mean(), statistic=w, p=p, p_corrected=min(1, 2 * p))
        plots.sig_bar(ax, k - 0.2, k + 0.2, 0.86, min(1, 2 * p))
    ax.set_xticks([0, 1], ["ON DSGCs", "ON-OFF DSGCs"])
    ax.set_ylabel("DSI")
    ax.set_ylim(0.25, 0.95)
    fig.savefig(OUT / "ed11h_dsi_on_onoff.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(1.6, 3.0), subplot_kw={"projection": "polar"})
    for pax, g in zip(axes, style.GENOTYPES):
        sub = al[(al.genotype == g) & (al.ds_type == "ON")]
        for t, r in zip(ds.angle_ret(sub), sub["dsi"]):
            pax.plot([t, t], [0, r], color=style.COLORS[g], lw=0.6, alpha=0.6)
        pax.set_rlim(0, 1)
        pax.set_rticks([0.5, 1])
        pax.set_xticks([])
        pax.set_title(f"{g} ON DSGCs (n = {len(sub)})", fontsize=6, color=style.COLORS[g])
    fig.savefig(OUT / "ed11i_on_dsgc_polar.pdf")
    plt.close(fig)


def examples_jk(cells, ex, angles):
    fig, axes = plt.subplots(2, 1, figsize=(4.4, 2.6), sharex=True)
    fig_k, axes_k = plt.subplots(2, 1, figsize=(1.4, 2.6), subplot_kw={"projection": "polar"})
    for ax, axk, g in zip(axes, axes_k, style.GENOTYPES):
        row = int(ex[g]["ed11_cell_row"]) - 1
        c = cells.iloc[row]
        d = np.asarray(ex[g]["ed11_dff"], float)                    # repeat x direction x frame
        n_rep, n_dir, n_fr = d.shape
        pd_idx = int(np.argmin(np.abs(np.rad2deg(angles) - np.rad2deg(c["pd"]))))
        d_c = np.roll(d, (n_dir + 1) // 2 - 1 - pd_idx, axis=1)    # PD in the centre (position 4)
        gap = 20
        for k in range(n_dir):
            x = (k * (n_fr + gap) + np.arange(n_fr)) / FRAME_RATE
            ax.plot(x, d_c[:, k].T, color=style.COLORS[g], alpha=0.25, lw=0.4)
            ax.plot(x, d_c[:, k].mean(axis=0), color=style.COLORS[g], lw=0.8)
        ax.set_ylabel("dF/F")
        ax.text(0.01, 0.9, f"DSI {c['dsi']:.2f}", transform=ax.transAxes, fontsize=6)
        mean_dir = d.mean(axis=(0, 2))
        axk.plot(np.r_[angles, angles[0]], np.r_[mean_dir, mean_dir[0]], color=style.COLORS[g], lw=1)
        axk.set_xticks([])
        axk.set_title("Mean dF/F", fontsize=6)
    axes[-1].set_xlabel("Time (s)")
    fig.savefig(OUT / "ed11j_example_traces.pdf")
    fig_k.savefig(OUT / "ed11k_example_polar.pdf")
    plt.close(fig)
    plt.close(fig_k)


def responses_lm(dsc, al_resp):
    labels = {0: "PD", 2: "+90", 4: "ND", 6: "-90"}
    fig, ax = plt.subplots(figsize=(3.0, 2.0))
    for i, (col, lab) in enumerate(labels.items()):
        vals = {g: al_resp[(dsc.genotype == g).to_numpy(), col] for g in style.GENOTYPES}
        for j, g in enumerate(style.GENOTYPES):
            plots.violin(ax, vals[g], i + (j - 0.5) * 0.4, style.COLORS[g])
        w, p = stats.ranksum(vals["WT"], vals["KO"])
        plots.sig_bar(ax, i - 0.2, i + 0.2, 4.6, min(1, 4 * p))
        add_stat(panel="ED11l", comparison=f"mean dF/F at {lab}", test="Mann-Whitney U (cells), Bonferroni x4",
                 n=f"WT {len(vals['WT'])} cells, KO {len(vals['KO'])} cells", WT=vals["WT"].mean(),
                 KO=vals["KO"].mean(), statistic=w, p=p, p_corrected=min(1, 4 * p))
    ax.set_xticks(range(4), list(labels.values()))
    ax.set_xlabel("Directions")
    ax.set_ylabel("Mean dF/F")
    fig.savefig(OUT / "ed11l_mean_dff_by_direction.pdf")
    plt.close(fig)

    # m: selectivity vs gain
    pdv, ndv = al_resp[:, 0], al_resp[:, 4]
    d = dsc.assign(pdnd=(pdv - ndv) / (pdv + ndv), mean_resp=al_resp.mean(axis=1))
    wt_ref = np.percentile(d.loc[d.genotype == "WT", "mean_resp"], 95, method="hazen")
    d["gain"] = d["mean_resp"] / wt_ref
    fig, ax = plt.subplots(figsize=(2.2, 2.0))
    for g in style.GENOTYPES:
        s = d[d.genotype == g]
        ax.scatter(s["gain"], s["pdnd"], s=2, color=style.COLORS[g], alpha=0.5, linewidths=0, label=g)
        mx, my, sx, sy = s.gain.mean(), s.pdnd.mean(), s.gain.std(ddof=1), s.pdnd.std(ddof=1)
        ax.plot([mx - sx, mx + sx], [my, my], color=style.COLORS[g], lw=1.2)
        ax.plot([mx, mx], [my - sy, my + sy], color=style.COLORS[g], lw=1.2)
    lmm = smf.mixedlm("gain ~ pdnd * C(genotype, Treatment('KO'))", d, groups=d["retina_id"]).fit(reml=False)
    df_resid = len(d) - len(lmm.fe_params)
    for name in lmm.fe_params.index:
        tval = lmm.fe_params[name] / lmm.bse_fe[name]
        add_stat(panel="ED11m", comparison=f"LMM term {name}", test="LMM gain ~ DSI*genotype + (1|retina), ML; t-test residual DF",
                 n=f"WT {(d.genotype == 'WT').sum()} cells, KO {(d.genotype == 'KO').sum()} cells, "
                   f"{d.retina_id.nunique()} retinas", WT=np.nan, KO=np.nan, statistic=tval,
                 p=2 * t_dist.sf(abs(tval), df_resid), p_corrected=np.nan)
    p_int = rows_stats[-1]["p"]
    ax.text(0.5, 0.95, f"DSI x genotype {stats.stars(p_int)}", transform=ax.transAxes, ha="center", fontsize=6)
    ax.set_xlabel("Response gain")
    ax.set_ylabel("DSI (PD-ND)/(PD+ND)")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    fig.savefig(OUT / "ed11m_dsi_vs_gain.pdf")
    plt.close(fig)
    d[["genotype", "recording_id", "retina_id", "roi", "dsi", "pdnd", "mean_resp", "gain"]].assign(
        **{f"dff_{lab}": al_resp[:, c] for c, lab in {0: "PD", 2: "plus90", 4: "ND", 6: "minus90"}.items()}
    ).to_csv(OUT / "ed11lm_source_data.csv", index=False)


def main():
    style.setup()
    OUT.mkdir(parents=True, exist_ok=True)
    cells, maps, ex = ds.load(config.DS_PATH)
    angles = np.atleast_1d(ex["WT"]["angles"]).astype(float)
    al = cells[cells["is_ds"] & cells["aligned"]]
    maps_abcf(cells, al)
    subtype_fractions(al)
    on_onoff(al)
    examples_jk(cells, ex, angles)
    dsm = cells["is_ds"].to_numpy()
    dsc = cells[dsm].reset_index(drop=True)
    al_resp = ds.pd_aligned(maps["mean_dff"][dsm], dsc["pd"].to_numpy(), angles)
    responses_lm(dsc, al_resp)
    st = pd.DataFrame(rows_stats)
    st.to_csv(OUT / "ed11_ds_stats.csv", index=False)
    al[["genotype", "recording_id", "retina_id", "roi", "dsi", "dsp", "ds_type", "pd_group", "pd_group_stability",
        "x_ret", "y_ret", "u_ret", "v_ret"]].to_csv(OUT / "ed11a_i_source_data.csv", index=False)
    with pd.option_context("display.width", 220, "display.max_colwidth", 48):
        print(st.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
