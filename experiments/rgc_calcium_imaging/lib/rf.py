"""Receptive-field dataset: selection, PD-axis profiles, mixed models.

Ported from retina_analysis_Matlab/receptive_fields (rf_ON_OFF_DSGCs.m, rf_ON_DSGCs.m,
get_area_center_surround_ON_cells.m, gaussian_fit_quality_histo.m). MATLAB indices in comments are 1-based.
"""
import numpy as np
import pandas as pd
import scipy.io
import statsmodels.formula.api as smf
from scipy.stats import t as t_dist

SNR_THR_DB = 15
CENTRE_MAX_PX = 2000
PIXEL_UM = 10
TROUGH_IDX = 49            # MATLAB 50
ND_RANGE = slice(19, 50)   # MATLAB 20:50
PD_RANGE = slice(49, 80)   # MATLAB 50:80


def load(path):
    d = scipy.io.loadmat(path, simplify_cells=True)
    cells = pd.DataFrame(d["cells"])
    for col in ["is_ds", "has_maps"]:
        cells[col] = cells[col].astype(bool)
    for col in ["cell_type", "retina_id"]:
        cells[col] = [t if isinstance(t, str) and t else "" for t in cells[col]]
    cells["fov_id"] = cells["genotype"] + "_" + cells["rf_fov"].astype(int).astype(str)
    return cells, d["maps"], pd.DataFrame(d["recordings"])


def analysed(cells, cell_type):
    """DS cells (DSI > 0.3, p < 0.05) with RF SNR > 15 dB of the given type ('ON' or 'ON-OFF')."""
    return cells["is_ds"] & (cells["snr_db"] > SNR_THR_DB) & (cells["cell_type"] == cell_type)


def centre_ok(cells):
    return cells["centre_px"] < CENTRE_MAX_PX


def shifted_profiles(aligned, surround_cap, axis=1):
    """PD-axis profile per cell (mean over rows of the PD-aligned RF), trough moved to the centre and normalised
    to -1; cells with an off-centre trough or a flank above the largest surround/centre ratio are dropped.
    aligned: [cell x row x col]. axis=2 gives the profile along the axis orthogonal to the PD (mean over columns;
    rows 20:50 are then D2, rows 50:80 D1). Returns (profiles [position, cell], kept indices)."""
    project = aligned.mean(axis=axis).T
    trough = project.argmin(axis=0)
    valid = np.flatnonzero((trough > 34) & (trough < 64))      # MATLAB 35 < I < 65
    p = project[:, valid]
    p = -p / p.min(axis=0)
    shifted = np.column_stack([np.roll(p[:, i], TROUGH_IDX - p[:, i].argmin()) for i in range(p.shape[1])])
    shifted = -shifted / shifted.min(axis=0)
    too_big = (shifted[ND_RANGE].max(axis=0) > surround_cap) | (shifted[PD_RANGE].max(axis=0) > surround_cap)
    return shifted[:, ~too_big], valid[~too_big]


def flank_surround(profiles):
    """95th percentile of the profile on the ND and PD side of the trough (MATLAB prctile)."""
    return (np.percentile(profiles[ND_RANGE], 95, axis=0, method="hazen"),
            np.percentile(profiles[PD_RANGE], 95, axis=0, method="hazen"))


def gls_se(fit, groups):
    """Standard errors of the fixed effects as MATLAB fitlme: Cov(beta) = (X' V^-1 X)^-1 with the variance
    parameters fixed at their (ML) estimates. groups: dict name -> labels per observation (FOV, cell);
    the first is the statsmodels grouping factor (cov_re), the others variance components."""
    X = np.asarray(fit.model.exog)
    V = fit.scale * np.eye(len(X))
    if fit.cov_re.shape[0]:                                   # random intercept of the grouping factor
        variances = {"__group__": fit.cov_re.iloc[0, 0]}
    else:
        variances = {}
    if fit.model.exog_vc is not None:
        variances.update(dict(zip(fit.model.exog_vc.names, np.atleast_1d(fit.vcomp))))
    for name, var in variances.items():
        lab = np.asarray(groups[name])
        V += var * (lab[:, None] == lab[None, :])
    vinv_x = np.linalg.solve(V, X)
    cov = np.linalg.inv(X.T @ vinv_x)
    return pd.Series(np.sqrt(np.diag(cov)), index=fit.fe_params.index)


def lmm_table(fit, n_obs, label, groups):
    """Fixed effects with t-tests on residual DF (MATLAB fitlme default)."""
    df = n_obs - len(fit.fe_params)
    se = gls_se(fit, groups)
    rows = []
    for name in fit.fe_params.index:
        t = fit.fe_params[name] / se[name]
        rows.append({"model": label, "term": name, "estimate": fit.fe_params[name], "t": t, "df": df,
                     "p": 2 * t_dist.sf(abs(t), df)})
    return pd.DataFrame(rows)


def lmm_genotype(df, outcome):
    """outcome ~ genotype + (1 | FOV), ML; WT is the reference (MATLAB term Genotype_hom)."""
    df = df.reset_index(drop=True)
    fit = smf.mixedlm(f"{outcome} ~ C(genotype, Treatment('WT'))", df, groups=df["fov_id"]).fit(reml=False)
    return lmm_table(fit, len(df), f"{outcome} ~ genotype + (1|FOV)", {"__group__": df["fov_id"]})


def lmm_pd_nd(long, cell_col="cell", ref="ND", ref_genotype="KO"):
    """surround ~ genotype * direction + (1 | FOV) + (1 | cell), ML; references KO and ND (as MATLAB; `ref` names
    the reference direction, e.g. D1 for the axis orthogonal to the PD).
    `ref_genotype` sets the reference genotype (KO as MATLAB; WT gives the direction effect within WT).
    FOV and cell are fitted as crossed random intercepts (as fitlme), so cell IDs are taken literally."""
    long = long.reset_index(drop=True)
    fit = smf.mixedlm(f"surround ~ C(genotype, Treatment('{ref_genotype}')) * C(direction, Treatment('{ref}'))", long,
                      groups=np.ones(len(long)), re_formula="0",
                      vc_formula={"fov": "0 + C(fov_id)", "cell": f"0 + C({cell_col})"}).fit(reml=False, method="lbfgs")
    return lmm_table(fit, len(long), "surround ~ genotype * direction + (1|FOV) + (1|cell)",
                     {"fov": long["fov_id"], "cell": long[cell_col]})


def lmm_genotype_by_side(long, sides, cell_col="cell"):
    """Genotype effect (WT - KO) on each side of the RF, from the model of lmm_pd_nd: the model is refitted with that
    side as the reference direction, so the genotype term is the contrast at that side (uncorrected for the
    number of sides). Returns {side: row of the genotype term}."""
    return {s: lmm_pd_nd(long, cell_col=cell_col, ref=s).iloc[1] for s in sides}


def lmm_direction_by_genotype(long, ref="ND", cell_col="cell"):
    """Direction effect (PD - ND, or D2 - D1 with ref="D1") within each genotype, and the genotype x direction
    interaction, from the model of lmm_pd_nd (refitted with that genotype as the reference).
    Returns {"WT": row, "KO": row, "interaction": row} (rows of the direction / interaction term)."""
    out = {g: lmm_pd_nd(long, cell_col=cell_col, ref=ref, ref_genotype=g).iloc[2] for g in ("WT", "KO")}
    out["interaction"] = lmm_pd_nd(long, cell_col=cell_col, ref=ref).iloc[3]
    return out
