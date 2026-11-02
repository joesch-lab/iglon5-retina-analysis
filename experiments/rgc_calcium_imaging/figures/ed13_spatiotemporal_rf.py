"""Extended Data Figure 13b: average spatiotemporal RF of the DSGCs (DSI > 0.3, SNR > 15 dB), WT vs Iglon5 KO.

Per cell (build_rf_spatiotemporal_dataset.m): RF of every latency, normalised, rotated so the PD points to +x and
averaged over rows 20:80 (get_temporalspatial_RF_together.m). Shown: mean over cells, x in um, latency of the
filter (-0.75 to 1.2 s). The centre peaks at -150 ms (WT) / -200 ms (KO) latency, or -50 ms after the per-recording
shift; the manuscript panel is labelled "Delay 0-1200 ms" with the centre near 200 ms, an offset that is not
derivable from the code (see README).
The original script was meant to shift every recording by its latency offset (delta_shift_*.mat, frames) but never
applied it (it assigns the whole vector as the shift). The main panel is the unshifted average; the average with each
recording shifted by its own offset is saved as ed13b_spatiotemporal_rf_shifted.pdf.
The published panel is drawn as in plot_spatiotemporal_RF_with_shift.m: the unshifted population average is moved
`shift_ms` (300 ms) to later lags and the view is cropped to -100...1600 ms, labelled "Delay (ms)". This is a display
offset, not a measured delay. It is written as ed13b_spatiotemporal_rf_delay.pdf; change it with
    python ed13_spatiotemporal_rf.py --shift-ms 300 --crop-ms -100 1600
(--shift-ms 0 draws the computed latency axis, cropped).
"""
import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config  # noqa: E402
from common import style  # noqa: E402

OUT = config.OUTPUT_DIR
VLIM = 0.12
SHIFT_MS = 300           # plot_spatiotemporal_RF_with_shift.m: shift_ms
CROP_MS = (-100, 1600)   # plot_spatiotemporal_RF_with_shift.m: ymin, ymax


def load(path):
    d = scipy.io.loadmat(path, simplify_cells=True)
    cells = pd.DataFrame(d["cells"])
    recs = pd.DataFrame(d["recordings"])
    return cells, recs, d["spatio_temp"].astype(float), np.asarray(d["latencies_s"], float), d["px_size_um"]


def shift_latency(S, frames):
    """Delay each cell's [latency x x] RF by `frames` (MATLAB: A(1+s:end) = rf(1:end-s)), padding with NaN."""
    out = np.full_like(S, np.nan)
    s = int(frames)
    if s > 0:
        out[s:] = S[:-s]
    elif s < 0:
        out[:s] = S[-s:]
    else:
        out[:] = S
    return out


def averages(cells, recs, S, shifted):
    avg, n = {}, {}
    for g in style.GENOTYPES:
        idx = np.flatnonzero(cells.genotype == g)
        X = S[idx]
        if shifted:
            frames = recs.set_index(["genotype", "rf_fov"]).shift_frames
            X = np.stack([shift_latency(x, frames[(g, k)]) for x, k in zip(X, cells.rf_fov.to_numpy()[idx])])
        avg[g], n[g] = np.nanmean(X, axis=0), len(idx)
    return avg, n


def display_shift(avg, lat_ms, shift_ms, crop_ms):
    """Population average moved shift_ms to later lags (whole bins, NaN-padded) and cropped to crop_ms, as in
    plot_spatiotemporal_RF_with_shift.m. Returns the shifted averages, the latency axis kept and the shift used (ms)."""
    bin_ms = np.median(np.diff(lat_ms))
    k = int(round(shift_ms / bin_ms))
    keep = (lat_ms >= crop_ms[0]) & (lat_ms <= crop_ms[1])
    return {g: shift_latency(a, k)[keep] for g, a in avg.items()}, lat_ms[keep], k * bin_ms


def plot(avg, n, lat_ms, x_um, fname, ylabel="Latency (ms)"):
    fig, axes = plt.subplots(1, 2, figsize=(3.6, 2.0), sharey=True)
    for ax, g in zip(axes, style.GENOTYPES):
        im = ax.imshow(avg[g], origin="lower", aspect="auto", cmap="RdBu_r", vmin=-VLIM, vmax=VLIM,
                       extent=[x_um[0], x_um[-1], lat_ms[0], lat_ms[-1]], interpolation="nearest")
        ax.set_title(f"{g} (n = {n[g]})", fontsize=7, color=style.COLORS[g])
        ax.set_xlabel("x (µm)")
    axes[0].set_ylabel(ylabel)
    fig.colorbar(im, ax=axes, ticks=[-VLIM, 0, VLIM], fraction=0.04, pad=0.03)
    fig.savefig(OUT / fname)
    plt.close(fig)


def main(shift_ms=SHIFT_MS, crop_ms=CROP_MS):
    style.setup()
    cells, recs, S, lat, px = load(config.SPATIOTEMPORAL_PATH)
    lat_ms = lat * 1000
    x_um = np.arange(S.shape[2]) * px
    rows = []
    unshifted = None
    for shifted, fname in ((False, "ed13b_spatiotemporal_rf.pdf"), (True, "ed13b_spatiotemporal_rf_shifted.pdf")):
        avg, n = averages(cells, recs, S, shifted)
        plot(avg, n, lat_ms, x_um, fname)
        unshifted = unshifted or avg
        for g in style.GENOTYPES:
            df = pd.DataFrame(avg[g], index=lat_ms, columns=x_um).rename_axis("latency_ms")
            df = df.stack().rename("mean_rf").reset_index().rename(columns={"level_1": "x_um"})
            rows.append(df.assign(genotype=g, n_cells=n[g], latency_shift="per recording" if shifted else "none"))
    # published panel: unshifted average, moved shift_ms to later lags, view cropped (plot_spatiotemporal_RF_with_shift.m)
    disp, lat_disp, used = display_shift(unshifted, lat_ms, shift_ms, crop_ms)
    plot(disp, n, lat_disp, x_um, "ed13b_spatiotemporal_rf_delay.pdf", ylabel="Delay (ms)")
    for g in style.GENOTYPES:
        df = pd.DataFrame(disp[g], index=lat_disp, columns=x_um).rename_axis("latency_ms")
        df = df.stack().rename("mean_rf").reset_index().rename(columns={"level_1": "x_um"})
        rows.append(df.assign(genotype=g, n_cells=n[g], latency_shift=f"display +{used:g} ms"))
    pd.concat(rows)[["latency_shift", "genotype", "n_cells", "latency_ms", "x_um", "mean_rf"]].to_csv(
        OUT / "ed13b_source_data.csv", index=False)
    print(f"cells: WT {n['WT']}, KO {n['KO']}; display shift {used:g} ms, view {crop_ms[0]}..{crop_ms[1]} ms")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--shift-ms", type=float, default=SHIFT_MS, help="display shift to later lags (default 300)")
    ap.add_argument("--crop-ms", type=float, nargs=2, default=CROP_MS, metavar=("MIN", "MAX"),
                    help="latency range shown (default -100 1600)")
    a = ap.parse_args()
    main(a.shift_ms, tuple(a.crop_ms))
