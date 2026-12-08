"""Figure 6 i-j: direction selectivity of RGCs across grating temporal frequencies, WT vs Iglon5 KO.

Reproduces final_grating_one_speed_selected.m (retina_analysis_Matlab, direction_selectivity_speeds_analysis/grating).

Cohort: DS cells selected once, at 1 Hz (250 um/s): DSI > 0.3 and shuffle p < 0.05. The same cells are followed at every
temporal frequency (no re-selection); DSI at each frequency is the DSI measured at that frequency.
Replicate = retina (cells averaged within retina, retinas weighted equally).

i: mean DSI per retina vs temporal frequency (thin lines: retinas; thick: mean +- SEM across retinas).
j: Delta DSI (WT - KO) per frequency: hierarchical bootstrap distribution (half violin; retinas, then cells within
   retinas, resampled with replacement), 95 % percentile CI (line) and observed difference of the retina means (dot).
Stars (i and j): exact permutation test on retina means (every split of the retinas into groups of the original sizes),
Benjamini-Hochberg over the 4 frequencies.
Supporting statistics in fig6ij_stats.csv: bootstrap p, rank-sum on retina means (BH), Cohen's d on retina means, and a
retina-level linear mixed model DSI ~ genotype * frequency + (1 | retina).
"""
import sys
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io
import statsmodels.formula.api as smf
from scipy.stats import gaussian_kde, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from common import style  # noqa: E402

GENOTYPES = style.GENOTYPES
COLORS = style.COLORS
SEL_FREQ_TAG = "1"        # 1 Hz = 1 cyc/s = 250 um/s
DSI_THR = 0.3
DSP_THR = 0.05
N_BOOT = 10000
SEED = 1


def freq_tag(freq):
    return f"{freq:g}".replace(".", "p")


def fdr_bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(q, 1)
    return out


def sem(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return x.std(ddof=1) / np.sqrt(len(x))


def load():
    d = scipy.io.loadmat(config.DATASET_PATH, simplify_cells=True)
    return pd.DataFrame(d["cells"]), d["stimulus"]


def cohort(cells):
    """DS cells at the selection frequency that have a retina id (cohort_dsi_matrix in the MATLAB script)."""
    dsi, dsp = cells[f"dsi_{SEL_FREQ_TAG}"], cells[f"dsp_{SEL_FREQ_TAG}"]
    rid = cells["retina_id"].astype(str)
    ok = (dsp < DSP_THR) & (dsi > DSI_THR) & np.isfinite(dsi) & np.isfinite(dsp) & ~rid.isin(["", "NaN", "nan"])
    return cells[ok].reset_index(drop=True)


def retina_table(coh, freqs):
    """Long table: one row per retina x frequency with the mean DSI of its DS cells."""
    rows = []
    for (g, r), sub in coh.groupby(["genotype", "retina_id"], sort=True):
        for f in freqs:
            v = sub[f"dsi_{freq_tag(f)}"]
            v = v[np.isfinite(v)]
            rows.append({"genotype": g, "retina_id": r, "n_fovs": sub["fov_id"].nunique(), "n_ds_cells": len(sub),
                         "freq_hz": f, "mean_dsi": v.mean(), "n_cells_with_dsi": len(v)})
    return pd.DataFrame(rows)


def hier_boot_means(Y, rid, n_boot, rng):
    """Retinas with replacement, then cells with replacement within each drawn retina.
    Returns [n_boot x n_freq]: mean over the drawn retinas of the retina means."""
    groups = [np.flatnonzero(rid == r) for r in np.unique(rid)]
    n_ret = len(groups)
    out = np.empty((n_boot, Y.shape[1]))
    for b in range(n_boot):
        draw = rng.integers(n_ret, size=n_ret)
        means = np.empty((n_ret, Y.shape[1]))
        for k, g in enumerate(draw):
            c = groups[g]
            means[k] = np.nanmean(Y[c[rng.integers(len(c), size=len(c))]], axis=0)
        out[b] = np.nanmean(means, axis=0)
    return out


def boot_p(B):
    """Two-sided bootstrap p for H0: difference = 0 (minimum 1 / n_boot)."""
    n = np.isfinite(B).sum(axis=0)
    p = 2 * np.minimum((B <= 0).sum(axis=0), (B >= 0).sum(axis=0)) / n
    return np.clip(p, 1 / n, 1)


def perm_test_means(a, b):
    """Exact two-sided permutation test on two sets of retina means (difference of means)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    v = np.concatenate([a, b])
    total, n_a, n_t = v.sum(), len(a), len(v)
    sums = np.array([v[list(c)].sum() for c in combinations(range(n_t), n_a)])
    d = sums / n_a - (total - sums) / (n_t - n_a)
    obs = a.mean() - b.mean()
    return float(np.mean(np.abs(d) >= abs(obs) - 1e-12)), len(sums)


def cohens_d(a, b):
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / sp


def retina_lmm(ret):
    """DSI ~ genotype * frequency + (1 | retina), REML, sum (effects) coding. Wald test of the interaction terms."""
    d = ret.dropna(subset=["mean_dsi"]).copy()
    d["freq"] = d["freq_hz"].map(lambda f: f"f{freq_tag(f)}")
    m = smf.mixedlm("mean_dsi ~ C(genotype, Sum) * C(freq, Sum)", d, groups=d["retina_id"]).fit(reml=True)
    names = [n for n in m.fe_params.index if ":" in n]
    w = m.wald_test(" = 0, ".join(names) + " = 0", scalar=True)
    return float(w.statistic), len(names), float(w.pvalue), len(d)


def style_freq_axis(ax, x, freqs):
    ax.set_xticks(x, [f"{f:g}" for f in freqs])
    ax.set_xlim(x[0] - 0.4, x[-1] + 0.5)
    ax.set_xlabel("Grating temporal frequency (Hz)")


def plot_dsi(ret, stats, freqs, x):
    fig, ax = plt.subplots(figsize=(2.0, 1.9))
    light = {"WT": (0.85, 0.85, 0.85, 0.8), "KO": (*(0.75 + 0.25 * np.array([144, 0, 0]) / 255), 0.5)}
    for g in GENOTYPES:
        for _, r in ret[ret.genotype == g].groupby("retina_id"):
            ax.plot(np.log2(r["freq_hz"]), r["mean_dsi"], color=light[g], lw=0.5)
    for g in GENOTYPES:
        ax.errorbar(x, stats[f"{g} mean"], stats[f"{g} SEM"], color=COLORS[g], lw=1.2, marker="o", ms=2.5,
                    mfc=COLORS[g], capsize=2, label=g)
    top = np.maximum(stats["WT mean"] + stats["WT SEM"], stats["KO mean"] + stats["KO SEM"])
    for xi, y, q in zip(x, top, stats["q_perm"]):
        s = style.stars(q)
        ax.text(xi, y + (0.015 if s == "n.s." else 0.005), s, ha="center", va="bottom", fontsize=6 if s == "n.s." else 9)
    style_freq_axis(ax, x, freqs)
    ax.set_ylabel("Average DSI per retina")
    ax.legend(frameon=False, fontsize=6, loc="lower left")
    return fig


def plot_delta(d_boot, stats, freqs, x):
    fig, ax = plt.subplots(figsize=(2.0, 1.9))
    ax.axhline(0, ls=":", color="0.4", lw=0.8)
    for k, xi in enumerate(x):
        b = d_boot[:, k][np.isfinite(d_boot[:, k])]
        yi = np.linspace(b.min(), b.max(), 200)
        f = gaussian_kde(b)(yi)
        f = f / f.max() * 0.35
        ax.fill(np.r_[xi, xi + f, xi], np.r_[yi[0], yi, yi[-1]], color="0.6", alpha=0.5, lw=0)
        ax.plot([xi, xi], [stats["ci_low"][k], stats["ci_high"][k]], color="k", lw=1.2)
        ax.plot(xi, stats["delta_dsi"][k], "o", color="k", ms=3)
        if stats["q_perm"][k] < 0.05:
            ax.text(xi, stats["ci_high"][k], style.stars(stats["q_perm"][k]), ha="center", va="bottom", fontsize=9)
    ax.set_ylim(-0.2, 0.4)
    style_freq_axis(ax, x, freqs)
    ax.set_ylabel("ΔDSI (WT − KO)")
    return fig


def main():
    style.setup()
    cells, stim = load()
    freqs = np.atleast_1d(stim["speeds_cyc_per_s"]).astype(float)
    speeds_um = np.atleast_1d(stim["speeds_um_per_s"]).astype(float)
    x = np.log2(freqs)
    coh = cohort(cells)
    ret = retina_table(coh, freqs)
    ret["speed_um_per_s"] = ret["freq_hz"].map(dict(zip(freqs, speeds_um)))

    # retina means [retina x frequency] and cell DSI [cell x frequency] per genotype
    R, Y, rid = {}, {}, {}
    for g in GENOTYPES:
        R[g] = ret[ret.genotype == g].pivot(index="retina_id", columns="freq_hz", values="mean_dsi")[freqs].to_numpy()
        sub = coh[coh.genotype == g]
        Y[g] = sub[[f"dsi_{freq_tag(f)}" for f in freqs]].to_numpy(float)
        rid[g] = sub["retina_id"].astype(str).to_numpy()

    rng = np.random.default_rng(SEED)
    d_boot = hier_boot_means(Y["WT"], rid["WT"], N_BOOT, rng) - hier_boot_means(Y["KO"], rid["KO"], N_BOOT, rng)
    ci = np.percentile(d_boot, [2.5, 97.5], axis=0)
    p_boot = boot_p(d_boot)

    rows = []
    for k, (f, s_um) in enumerate(zip(freqs, speeds_um)):
        a, b = R["WT"][:, k], R["KO"][:, k]
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        p_perm, n_perm = perm_test_means(a, b)
        rs = mannwhitneyu(a, b, alternative="two-sided", method="auto")
        rows.append({"panel": "6i-j", "freq_hz": f, "speed_um_per_s": s_um,
                     "n": f"WT {len(a)} retinas ({len(Y['WT'])} cells), KO {len(b)} retinas ({len(Y['KO'])} cells)",
                     "WT mean": a.mean(), "WT SEM": sem(a), "KO mean": b.mean(), "KO SEM": sem(b),
                     "delta_dsi": a.mean() - b.mean(), "ci_low": ci[0, k], "ci_high": ci[1, k], "p_boot": p_boot[k],
                     "n_perm": n_perm, "p_perm": p_perm, "ranksum_U": rs.statistic, "p_ranksum": rs.pvalue,
                     "cohens_d": cohens_d(a, b)})
    stats = pd.DataFrame(rows)
    stats["q_perm"] = fdr_bh(stats["p_perm"])
    stats["q_ranksum"] = fdr_bh(stats["p_ranksum"])
    stats["stars"] = [style.stars(q) for q in stats["q_perm"]]
    cols = ["panel", "freq_hz", "speed_um_per_s", "n", "WT mean", "WT SEM", "KO mean", "KO SEM", "delta_dsi",
            "ci_low", "ci_high", "p_boot", "n_perm", "p_perm", "q_perm", "stars", "ranksum_U", "p_ranksum",
            "q_ranksum", "cohens_d"]
    stats = stats[cols]

    chi2, df, p_int, n_obs = retina_lmm(ret)
    lmm_row = pd.DataFrame([{"panel": "6i-j", "n": f"{n_obs} retina x frequency observations",
                             "test": "retina-level LMM DSI ~ genotype*frequency + (1|retina), REML, sum coding; "
                                     f"Wald chi2({df}) of the genotype x frequency interaction",
                             "statistic": chi2, "p": p_int}])
    stats_out = pd.concat([stats.assign(test="per frequency: exact permutation test on retina means (stars, BH q); "
                                             "hierarchical bootstrap Delta DSI, 95% CI, p; rank-sum on retina means (BH q)"),
                           lmm_row], ignore_index=True)

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_dsi(ret, stats, freqs, x).savefig(config.OUTPUT_DIR / "fig6i_dsi_frequency.pdf")
    plot_delta(d_boot, stats, freqs, x).savefig(config.OUTPUT_DIR / "fig6j_delta_dsi.pdf")
    ret.to_csv(config.OUTPUT_DIR / "fig6ij_source_data.csv", index=False)
    pd.DataFrame(d_boot, columns=[f"delta_dsi_{f:g}Hz" for f in freqs]).to_csv(
        config.OUTPUT_DIR / "fig6j_bootstrap.csv", index=False)
    stats_out.to_csv(config.OUTPUT_DIR / "fig6ij_stats.csv", index=False)

    print(f"DS cohort @ 1 Hz: WT {len(Y['WT'])} cells / {R['WT'].shape[0]} retinas, "
          f"KO {len(Y['KO'])} cells / {R['KO'].shape[0]} retinas")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(stats.drop(columns=["panel", "n"]).round(4).to_string(index=False))
    print(f"genotype x frequency interaction (retina LMM): Wald chi2({df}) = {chi2:.2f}, p = {p_int:.3g}")


if __name__ == "__main__":
    main()
