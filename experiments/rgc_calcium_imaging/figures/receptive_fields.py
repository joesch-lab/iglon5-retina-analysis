"""Figure 4o-r, Extended Data Figure 12a-e and 13c-e: receptive fields of ON-OFF and ON DSGCs, WT vs Iglon5 KO.

Cells: DSGCs (DSI > 0.3, p < 0.05) with RF SNR > 15 dB, ON-OFF or ON (manual classification).
Centre size and surround: cells with centre < 2000 px. 10 um pixels.
Fig 4o / ED12b: PD-aligned average spatial RF and normalised profile along the PD axis.
Fig 4p, q / ED12c, d: centre size (mm2), relative surround strength (surround/centre);
    LMM outcome ~ genotype + (1 | FOV), ML, t-test residual DF (as MATLAB fitlme).
Fig 4r / ED12e: PD vs ND surround (95th percentile of the profile on each flank);
    LMM surround ~ genotype * direction + (1 | FOV) + (1 | cell), ML. Reported with unique cell IDs; the original
    script gave some WT and KO cells the same ID (rows "orig. cell IDs" reproduce its numbers).
    Inset: asymmetry index (PD-ND)/(PD+ND), Mann-Whitney U (cells).
ED12a: example ON DSGCs (as rf_ON_DSGCs.m: cell 6 WT, 24 KO).
ED13d: R2 of the fit and SNR, DSGCs with SNR > 15 dB; two-sample KS.  ED13e: PD-axis profiles of each cell.
ED13a: example DSGC RF and cross-section (cells: EXAMPLES_ED13A).  ED13f, g: profile and flank surround
    along the axis orthogonal to the PD (D1 below, D2 above the trough); same selection and LMM as Fig 4r.
Reproduces rf_ON_OFF_DSGCs.m, rf_ON_DSGCs.m and gaussian_fit_quality_histo.m (retina_analysis_Matlab).
"""
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from lib import ds, plots, rf, stats  # noqa: E402
from common import style  # noqa: E402

warnings.filterwarnings("ignore", category=Warning, module="statsmodels")
OUT = config.OUTPUT_DIR
PANELS = {"ON-OFF": {"avg": "fig4o", "size": "fig4p", "sur": "fig4q", "pdnd": "fig4r"},
          "ON": {"avg": "ed12b", "size": "ed12c", "sur": "ed12d", "pdnd": "ed12e"}}
rows_stats = []


def x_um(n):
    return (np.arange(n) - rf.TROUGH_IDX) * rf.PIXEL_UM


def analyse(cells, maps, typ):
    a = cells[rf.analysed(cells, typ)]
    ok = rf.centre_ok(a)
    res = {"cells": a, "ok": ok, "avg": {}, "prof": {}, "long": []}
    for g in style.GENOTYPES:
        rows = a.index[a.genotype == g]
        aligned = maps["rf_spatial_pd"][rows.to_numpy()].astype(float)
        res["avg"][g] = aligned.mean(axis=0)
        res[f"aligned_{g}"] = aligned
        prof, kept = rf.shifted_profiles(aligned, a.loc[ok & (a.genotype == g), "surround_ratio"].max())
        nd, pdv = rf.flank_surround(prof)
        res["prof"][g] = prof
        n_wt = len(res["long"]) // 2 if g == "KO" else None
        for k, (x, y) in enumerate(zip(nd, pdv)):
            r = rows[kept[k]]
            orig_id = kept[k] + 1 if g == "WT" else n_wt + kept[k] + 1     # Cell_id of the original script
            for dname, v in (("ND", x), ("PD", y)):
                res["long"].append(dict(genotype=g, direction=dname, surround=v, fov_id=a.loc[r, "fov_id"],
                                        recording_id=a.loc[r, "recording_id"], cell=f"{g}_{r}", orig_cell=orig_id))
    res["long"] = pd.DataFrame(res["long"])
    return res


def plot_average(res, typ, fname):
    fig = plt.figure(figsize=(3.0, 1.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.5], wspace=0.45, hspace=0.15)
    sign = -1 if typ == "ON" else 1             # ON centres were inverted for alignment: show them positive
    for row, g in enumerate(style.GENOTYPES):
        ax = fig.add_subplot(gs[row, 0])
        im = ax.imshow(sign * res["avg"][g], cmap="RdBu_r", vmin=-0.3, vmax=0.3, interpolation="nearest")
        c = 50
        ax.annotate("", xy=(c + 25, c), xytext=(c, c), arrowprops=dict(arrowstyle="->", lw=0.8))
        ax.set_xticks([]); ax.set_yticks([])
        ax.text(3, 12, f"{g} (n = {len(res['aligned_' + g])})", fontsize=6, color=style.COLORS[g])
    cax = fig.add_axes([0.06, 0.35, 0.012, 0.3])
    fig.colorbar(im, cax=cax, ticks=[-0.3, 0.3])
    cax.yaxis.set_ticks_position("left")
    ax = fig.add_subplot(gs[:, 1])
    for g in style.GENOTYPES:
        p = res["prof"][g]
        ax.plot(x_um(p.shape[0]), sign * p.mean(axis=1), color=style.COLORS[g], lw=1.2, label=f"{g} (n = {p.shape[1]})")
    ax.set_xlim(-500, 500)
    ax.set_xlabel("Cross-section (µm)")
    ax.set_ylabel("Average normalized intensity")
    ax.legend(frameon=False, fontsize=6)
    ax.set_title(f"{typ} DSGCs", fontsize=7)
    fig.savefig(OUT / fname)
    plt.close(fig)


def plot_size_surround(res, typ, panels):
    d = res["cells"][res["ok"]].assign(centre_mm2=lambda t: t["centre_px"] * (rf.PIXEL_UM / 1000) ** 2)
    for key, col, label in (("size", "centre_mm2", f"{typ} DSGCs centre size (mm$^2$)"),
                            ("sur", "surround_ratio", f"{typ} DSGCs relative surround strength")):
        tab = rf.lmm_genotype(d, col)
        term = tab.iloc[-1]
        n = f"WT {(d.genotype == 'WT').sum()} cells / {d[d.genotype == 'WT'].fov_id.nunique()} FOVs, " \
            f"KO {(d.genotype == 'KO').sum()} cells / {d[d.genotype == 'KO'].fov_id.nunique()} FOVs"
        rows_stats.append(dict(panel=panels[key], comparison=label, test="LMM ~ genotype + (1|FOV), ML", n=n,
                               term="genotype (KO - WT)", estimate=term["estimate"], statistic=term["t"], p=term["p"]))
        fig, ax = plt.subplots(figsize=(1.6, 1.9))
        for k, g in enumerate(style.GENOTYPES):
            plots.violin(ax, d.loc[d.genotype == g, col], k, style.COLORS[g], width=0.6)
        top = d[col].quantile(0.995)
        plots.sig_bar(ax, 0, 1, top * 1.05, term["p"])
        ax.set_xticks([0, 1], style.GENOTYPES)
        ax.set_ylabel(label)
        ax.set_ylim(0, top * 1.2)
        fig.savefig(OUT / f"{panels[key]}_{'centre_size' if key == 'size' else 'surround'}_{typ.replace('-', '')}.pdf")
        plt.close(fig)
    d[["genotype", "recording_id", "fov_id", "retina_id", "dsi", "snr_db", "centre_px", "centre_mm2",
       "surround_ratio"]].to_csv(OUT / f"{panels['size']}{panels['sur'][-1]}_source_data.csv", index=False)


def plot_pdnd(res, typ, panel):
    L = res["long"]
    tab = rf.lmm_pd_nd(L)
    orig = rf.lmm_pd_nd(L, cell_col="orig_cell")
    names = {1: "genotype (WT - KO, at ND)", 2: "direction (PD - ND, in KO)", 3: "genotype x direction"}
    for i, nm in names.items():
        for t, lab in ((tab, ""), (orig, " [orig. cell IDs]")):
            rows_stats.append(dict(panel=panel, comparison=f"{typ} PD/ND surround{lab}",
                                   test="LMM surround ~ genotype*direction + (1|FOV) + (1|cell), ML",
                                   n=f"WT {(L.genotype == 'WT').sum() // 2} cells, KO {(L.genotype == 'KO').sum() // 2} cells",
                                   term=nm, estimate=t.iloc[i]["estimate"], statistic=t.iloc[i]["t"], p=t.iloc[i]["p"]))
    n_cells = f"WT {(L.genotype == 'WT').sum() // 2} cells, KO {(L.genotype == 'KO').sum() // 2} cells"
    side_p = {}
    for lab, col in (("", "cell"), (" [orig. cell IDs]", "orig_cell")):
        for side, t in rf.lmm_genotype_by_side(L, ("ND", "PD"), cell_col=col).items():
            side_p.setdefault(col, {})[side] = t["p"]
            rows_stats.append(dict(panel=panel, comparison=f"{typ} PD/ND surround{lab}",
                                   test="LMM surround ~ genotype*direction + (1|FOV) + (1|cell), ML; genotype contrast at the side",
                                   n=n_cells, term=f"genotype (WT - KO) at {side}", estimate=t["estimate"],
                                   statistic=t["t"], p=t["p"]))
    dir_p = {}
    for lab, col in (("", "cell"), (" [orig. cell IDs]", "orig_cell")):
        for key, t in rf.lmm_direction_by_genotype(L, "ND", cell_col=col).items():
            dir_p.setdefault(col, {})[key] = t["p"]
            rows_stats.append(dict(panel=panel, comparison=f"{typ} PD/ND surround{lab}",
                                   test="LMM surround ~ genotype*direction + (1|FOV) + (1|cell), ML; direction effect",
                                   n=n_cells, term=("genotype x direction" if key == "interaction"
                                                    else f"direction (PD - ND, in {key}), genotype as reference"),
                                   estimate=t["estimate"], statistic=t["t"], p=t["p"]))
    w = L.pivot_table(index=["genotype", "cell"], columns="direction", values="surround").reset_index()
    w["asymmetry"] = (w.PD - w.ND) / (w.PD + w.ND)
    ai = {g: w.loc[w.genotype == g, "asymmetry"].to_numpy() for g in style.GENOTYPES}
    u, p_ai = stats.ranksum(ai["WT"], ai["KO"])
    rows_stats.append(dict(panel=panel + " inset", comparison=f"{typ} asymmetry index", test="Mann-Whitney U (cells)",
                           n=f"WT {len(ai['WT'])}, KO {len(ai['KO'])} cells", term="", estimate=np.nan, statistic=u, p=p_ai))
    fig, ax = plt.subplots(figsize=(2.1, 2.0))
    for g in style.GENOTYPES:
        s = w[w.genotype == g]
        ax.scatter(s.ND, s.PD, s=3, color=style.COLORS[g], alpha=0.4, linewidths=0, label=g)
        ax.plot([s.ND.mean() - s.ND.std(ddof=1), s.ND.mean() + s.ND.std(ddof=1)], [s.PD.mean()] * 2, color=style.COLORS[g], lw=1.2)
        ax.plot([s.ND.mean()] * 2, [s.PD.mean() - s.PD.std(ddof=1), s.PD.mean() + s.PD.std(ddof=1)], color=style.COLORS[g], lw=1.2)
    ax.plot([-0.5, 2], [-0.5, 2], "k--", lw=0.6)
    ax.set_xlim(-0.5, 2); ax.set_ylim(-0.5, 2)
    ax.set_xlabel("ND relative surround strength")
    ax.set_ylabel("PD relative surround strength")
    dp = dir_p["cell"]
    ax.text(0.02, 0.97, f"PD - ND  WT {stats.stars(dp['WT'])}  KO {stats.stars(dp['KO'])}\n"
                        f"WT vs KO (genotype x direction) {stats.stars(dp['interaction'])}",
            transform=ax.transAxes, fontsize=5.5, va="top")
    ins = ax.inset_axes([0.68, 0.12, 0.28, 0.35])
    plots.box_points(ins, ai, "")
    ins.set_title(f"asym. index {stats.stars(p_ai)}", fontsize=5)
    ins.tick_params(labelsize=5)
    fig.savefig(OUT / f"{panel}_pd_nd_surround_{typ.replace('-', '')}.pdf")
    plt.close(fig)
    w.to_csv(OUT / f"{panel}_source_data.csv", index=False)


def examples_ed12a(res):
    fig, axes = plt.subplots(2, 2, figsize=(2.6, 2.4), gridspec_kw={"width_ratios": [1, 1.3]})
    for row, (g, idx) in enumerate((("WT", 6), ("KO", 24))):
        m = res[f"aligned_{g}"][idx - 1]
        axes[row, 0].imshow(-m, cmap="RdBu_r", vmin=-0.5, vmax=0.5, interpolation="nearest")   # ON centre positive
        axes[row, 0].set_axis_off()
        X = m[19:80].copy()                                   # rows 20:80, zeros (rotation fill) ignored
        X[X == 0] = np.nan
        prof = np.nanmean(X, axis=0)
        prof = prof / np.nanmin(prof)                         # centre = 1
        cols = np.arange(24, 85)
        axes[row, 1].plot((cols - 50) * rf.PIXEL_UM, prof[cols], color=style.COLORS[g], lw=1)
        axes[row, 1].set_ylabel("Normalized intensity", fontsize=6)
    axes[1, 1].set_xlabel("Cross-section (µm)")
    fig.savefig(OUT / "ed12a_example_on_dsgc.pdf")
    plt.close(fig)


def quality_ed13d(cells):
    a = cells[cells.is_ds & (cells.snr_db > rf.SNR_THR_DB)]
    fig, axes = plt.subplots(2, 1, figsize=(2.2, 2.6))
    for ax, col, label, bins in ((axes[0], "r2_centre_surround", "R² score of RF fit", np.arange(0, 1.0001, 0.03)),
                                 (axes[1], "snr_db", "SNR (dB)", np.arange(15, 30.01, 0.5))):
        vals = {g: a.loc[a.genotype == g, col].dropna().to_numpy() for g in style.GENOTYPES}
        for g in style.GENOTYPES:
            ax.hist(vals[g], bins=bins, weights=np.ones(len(vals[g])) / len(vals[g]), color=style.COLORS[g],
                    alpha=0.4, label=f"{g} (n = {len(vals[g])})")
        d, p = ds.kstest2(vals["WT"], vals["KO"])
        ax.set_title(f"KS {stats.stars(p)}", fontsize=6)
        ax.set_xlabel(label)
        ax.set_ylabel("Probability")
        rows_stats.append(dict(panel="ED13d", comparison=label, test="two-sample KS (cells)",
                               n=f"WT {len(vals['WT'])}, KO {len(vals['KO'])} cells", term="", estimate=np.nan,
                               statistic=d, p=p))
    axes[0].legend(frameon=False, fontsize=5)
    fig.tight_layout()
    fig.savefig(OUT / "ed13d_fit_quality.pdf")
    plt.close(fig)
    a[["genotype", "recording_id", "cell_type", "dsi", "snr_db", "r2_centre", "r2_centre_surround"]].to_csv(
        OUT / "ed13d_source_data.csv", index=False)


def heatmaps_ed13e(results):
    fig, axes = plt.subplots(2, 2, figsize=(3.6, 3.4), gridspec_kw={"height_ratios": [4, 1]})
    for col, g in enumerate(style.GENOTYPES):
        for row, typ in enumerate(("ON-OFF", "ON")):
            p = results[typ]["prof"][g]
            sign = -1 if typ == "ON" else 1
            ax = axes[row, col]
            ax.imshow(sign * p.T, aspect="auto", cmap="RdBu_r", vmin=-1.3, vmax=1.3,
                      extent=[x_um(p.shape[0])[0], x_um(p.shape[0])[-1], p.shape[1], 0])
            ax.set_title(f"{g} {typ} DSGCs (n = {p.shape[1]})", fontsize=6, color=style.COLORS[g])
            ax.set_xlim(-500, 500)
            ax.set_xlabel("x (µm)  ND ← → PD", fontsize=6)
    fig.tight_layout()
    fig.savefig(OUT / "ed13e_pd_axis_profiles.pdf")
    plt.close(fig)


def y_um(n):
    """Position along the axis orthogonal to the PD: y points up, so rows above the trough (D2) are positive."""
    return -(np.arange(n) - rf.TROUGH_IDX) * rf.PIXEL_UM


def analyse_orthogonal(res):
    """ED13 f, g: profile and flank surround along the axis orthogonal to the PD (mean over the columns of the
    PD-aligned RF). D2 is the flank above the trough, D1 the flank below (as in the ED13e inset)."""
    a, ok = res["cells"], res["ok"]
    out = {"prof": {}, "long": []}
    for g in style.GENOTYPES:
        rows = a.index[a.genotype == g]
        prof, kept = rf.shifted_profiles(res[f"aligned_{g}"], a.loc[ok & (a.genotype == g), "surround_ratio"].max(),
                                         axis=2)
        d2, d1 = rf.flank_surround(prof)
        out["prof"][g] = prof
        for k in range(prof.shape[1]):
            r = rows[kept[k]]
            for name, v in (("D1", d1[k]), ("D2", d2[k])):
                out["long"].append(dict(genotype=g, direction=name, surround=v, fov_id=a.loc[r, "fov_id"],
                                        recording_id=a.loc[r, "recording_id"], cell=f"{g}_{r}"))
    out["long"] = pd.DataFrame(out["long"])
    return out


def plot_orthogonal_profiles(orth):
    fig, axes = plt.subplots(2, 1, figsize=(2.2, 3.2))
    source = []
    for ax, typ in zip(axes, ("ON-OFF", "ON")):
        sign = -1 if typ == "ON" else 1
        for g in style.GENOTYPES:
            p = orth[typ]["prof"][g]
            m, se = p.mean(axis=1), p.std(axis=1, ddof=1) / np.sqrt(p.shape[1])
            ax.plot(y_um(p.shape[0]), sign * m, color=style.COLORS[g], lw=1.2, label=f"{g} (n = {p.shape[1]})")
            source.append(pd.DataFrame({"cell_type": typ, "genotype": g, "y_um": y_um(p.shape[0]), "mean": sign * m,
                                        "sem": se, "n": p.shape[1]}))
        ax.set_xlim(-500, 500)
        ax.set_title(f"{typ} DSGCs", fontsize=7)
        ax.set_ylabel("Mean normalized intensity")
        ax.legend(frameon=False, fontsize=5, loc="lower right" if typ == "ON-OFF" else "upper right")
        ax.text(0.03, 0.04, "D1", transform=ax.transAxes, color="0.5", fontsize=7)
        ax.text(0.9, 0.04, "D2", transform=ax.transAxes, color="0.5", fontsize=7)
    axes[1].set_xlabel("y (µm)")
    fig.tight_layout()
    fig.savefig(OUT / "ed13f_orthogonal_profiles.pdf")
    plt.close(fig)
    pd.concat(source).to_csv(OUT / "ed13f_source_data.csv", index=False)


def plot_d1d2(orth, typ):
    L = orth[typ]["long"]
    tab = rf.lmm_pd_nd(L, ref="D1")
    names = {1: "genotype (WT - KO, at D1)", 2: "direction (D2 - D1, in KO)", 3: "genotype x direction"}
    for i, nm in names.items():
        rows_stats.append(dict(panel="ED13g", comparison=f"{typ} D1/D2 surround",
                               test="LMM surround ~ genotype*direction + (1|FOV) + (1|cell), ML",
                               n=f"WT {(L.genotype == 'WT').sum() // 2} cells, KO {(L.genotype == 'KO').sum() // 2} cells",
                               term=nm, estimate=tab.iloc[i]["estimate"], statistic=tab.iloc[i]["t"], p=tab.iloc[i]["p"]))
    n_cells = f"WT {(L.genotype == 'WT').sum() // 2} cells, KO {(L.genotype == 'KO').sum() // 2} cells"
    side_p = {}
    for side, t in rf.lmm_genotype_by_side(L, ("D1", "D2")).items():
        side_p[side] = t["p"]
        rows_stats.append(dict(panel="ED13g", comparison=f"{typ} D1/D2 surround",
                               test="LMM surround ~ genotype*direction + (1|FOV) + (1|cell), ML; genotype contrast at the side",
                               n=n_cells, term=f"genotype (WT - KO) at {side}", estimate=t["estimate"],
                               statistic=t["t"], p=t["p"]))
    dir_p = {}
    for key, t in rf.lmm_direction_by_genotype(L, "D1").items():
        dir_p[key] = t["p"]
        rows_stats.append(dict(panel="ED13g", comparison=f"{typ} D1/D2 surround",
                               test="LMM surround ~ genotype*direction + (1|FOV) + (1|cell), ML; direction effect",
                               n=n_cells, term=("genotype x direction" if key == "interaction"
                                                else f"direction (D2 - D1, in {key}), genotype as reference"),
                               estimate=t["estimate"], statistic=t["t"], p=t["p"]))
    w = L.pivot_table(index=["genotype", "cell", "recording_id", "fov_id"], columns="direction",
                      values="surround").reset_index()
    ai = {g: ((w.D2 - w.D1) / (w.D2 + w.D1))[w.genotype == g].to_numpy() for g in style.GENOTYPES}
    u, p_ai = stats.ranksum(ai["WT"], ai["KO"])
    rows_stats.append(dict(panel="ED13g", comparison=f"{typ} asymmetry index (D2-D1)/(D2+D1)",
                           test="Mann-Whitney U (cells)", n=f"WT {len(ai['WT'])}, KO {len(ai['KO'])} cells", term="",
                           estimate=np.nan, statistic=u, p=p_ai))
    fig, ax = plt.subplots(figsize=(2.1, 2.0))
    for g in style.GENOTYPES:
        s = w[w.genotype == g]
        ax.scatter(s.D1, s.D2, s=3, color=style.COLORS[g], alpha=0.4, linewidths=0, label=g)
        ax.plot([s.D1.mean() - s.D1.std(ddof=1), s.D1.mean() + s.D1.std(ddof=1)], [s.D2.mean()] * 2,
                color=style.COLORS[g], lw=1.2)
        ax.plot([s.D1.mean()] * 2, [s.D2.mean() - s.D2.std(ddof=1), s.D2.mean() + s.D2.std(ddof=1)],
                color=style.COLORS[g], lw=1.2)
    ax.plot([-0.5, 2], [-0.5, 2], "k--", lw=0.6)
    ax.set_xlim(-0.5, 2); ax.set_ylim(-0.5, 2)
    ax.set_xlabel("D1 relative surround strength")
    ax.set_ylabel("D2 relative surround strength")
    ax.set_title(f"{typ} DSGCs", fontsize=7)
    fig.savefig(OUT / f"ed13g_d1_d2_surround_{typ.replace('-', '')}.pdf")
    plt.close(fig)
    w.insert(0, "cell_type", typ)
    return w


# Cells of ED13a (dataset rows), as receptive_fields_in_time_example.m: DS cell 20 of recording 20231129-162909 (WT, ROI 51)
# and DS cell 50 of recording 20240618-155159 (KO, ROI 412; classified ON in the dataset).
EXAMPLES_ED13A = {"WT": 50, "KO": 3323}


def examples_ed13a(maps, cells):
    """PD-aligned RF and its profile along the PD axis (mean over all rows, as the original script), centre = -1."""
    fig, axes = plt.subplots(2, 2, figsize=(2.6, 2.4), gridspec_kw={"width_ratios": [1, 1.3]})
    for row, g in enumerate(style.GENOTYPES):
        m = maps["rf_spatial_pd"][EXAMPLES_ED13A[g]].astype(float)
        axes[row, 0].imshow(m, cmap="RdBu_r", vmin=-0.3, vmax=0.3, interpolation="nearest")
        axes[row, 0].annotate("", xy=(75, 50), xytext=(50, 50), arrowprops=dict(arrowstyle="->", lw=0.8))
        axes[row, 0].set_axis_off()
        prof = m.mean(axis=0)
        prof = prof / -prof.min()
        cols = np.arange(24, 85)
        axes[row, 1].plot((cols - 50) * rf.PIXEL_UM, prof[cols], color=style.COLORS[g], lw=1)
        axes[row, 1].set_ylabel("Normalized intensity", fontsize=6)
    axes[1, 1].set_xlabel("Cross-section (µm)")
    fig.tight_layout()
    fig.savefig(OUT / "ed13a_example_rf.pdf")
    plt.close(fig)
    cells.loc[list(EXAMPLES_ED13A.values()), ["genotype", "recording_id", "rf_fov", "cell_type", "dsi", "snr_db",
                                              "centre_px"]].rename_axis("dataset_row").reset_index().to_csv(
        OUT / "ed13a_source_data.csv", index=False)


def main():
    style.setup()
    OUT.mkdir(parents=True, exist_ok=True)
    cells, maps, recs = rf.load(config.RF_PATH)
    results = {}
    for typ, panels in PANELS.items():
        res = analyse(cells, maps, typ)
        results[typ] = res
        plot_average(res, typ, f"{panels['avg']}_average_rf_{typ.replace('-', '')}.pdf")
        plot_size_surround(res, typ, panels)
        plot_pdnd(res, typ, panels["pdnd"])
    examples_ed12a(results["ON"])
    quality_ed13d(cells)
    heatmaps_ed13e(results)
    examples_ed13a(maps, cells)
    orth = {typ: analyse_orthogonal(results[typ]) for typ in results}
    plot_orthogonal_profiles(orth)
    pd.concat([plot_d1d2(orth, typ) for typ in orth]).to_csv(OUT / "ed13g_source_data.csv", index=False)
    st = pd.DataFrame(rows_stats)
    st.to_csv(OUT / "rf_stats.csv", index=False)
    recs.to_csv(OUT / "rf_recordings.csv", index=False)
    with pd.option_context("display.width", 230, "display.max_colwidth", 42):
        print(st.drop(columns="test").to_string(index=False))


if __name__ == "__main__":
    main()
