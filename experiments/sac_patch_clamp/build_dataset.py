"""Build data/sac_patch_clamp/sac_patch_clamp.mat from the raw .abf files and source tables.

Needs the raw recordings (config.RAW_ABF_DIR). The figure scripts only need the .mat.

    python experiments/sac_patch_clamp/build_dataset.py
"""
import re
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import pyabf

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config  # noqa: E402
from lib import abf_io, dataset, ipsc  # noqa: E402

SRC = config.SOURCE_TABLES_DIR

# Ramp protocol: 29 sweeps of increasing light duration, 0.02-0.58 ms in 0.02 ms steps
RAMP_N_SWEEPS = 29
RAMP_STIM_MS = np.round(0.02 * np.arange(1, RAMP_N_SWEEPS + 1), 2)
RA_MAX_MOHM = 20.0
RAMP_TRACE_WIN_S = (0.45, 0.70)

# BMI protocol: phases = last 3 sweeps before BMI, last 3 sweeps before wash, last 3 sweeps of the recording
BMI_SWEEPS_PER_PHASE = 3
BMI_TRACE_WIN_S = (0.45, 0.75)

# 10 Hz train: amplitudes measured in Clampfit (source tables); raw traces kept for the two example cells
TRAIN_TRACE_WIN_S = (0.40, 4.0)
TRAIN_EXAMPLES = {"WT": "2026_03_17_0001.abf", "KO": "2026_02_26_0006.abf"}
TRAIN_PROTOCOL = "Peter10hz opto 1ms"


def measure_sweep(abf, sweep, window):
    t, i = abf_io.get_sweep(abf, sweep)
    i_corr = ipsc.baseline_correct(t, i)
    amp, latency = ipsc.peak(t, i_corr)
    return amp, latency, ipsc.resample(t, i_corr, window)


def build_ramp(index):
    md = abf_io.read_metadata(SRC / "ramp_metadata.csv")
    # a cell recorded twice: keep the last recording
    md = md.drop_duplicates(subset=["Date", "Mouse", "Retina", "Cell"], keep="last")
    md["Ra"] = pd.to_numeric(md["Ra"], errors="coerce")
    md = md[md["Ra"] <= RA_MAX_MOHM].reset_index(drop=True)

    t = ipsc.time_axis(RAMP_TRACE_WIN_S)
    n = len(md)
    trace = np.full((n, RAMP_N_SWEEPS, len(t)), np.nan, dtype=np.float32)
    amp = np.full((n, RAMP_N_SWEEPS), np.nan)
    latency = np.full((n, RAMP_N_SWEEPS), np.nan)
    protocol, rate = [], []

    for c, row in md.iterrows():
        abf = abf_io.load_abf(row["abf_file"], index)
        for s in range(RAMP_N_SWEEPS):
            pulse = abf_io.light_pulse_ms(abf, s)
            if not np.isclose(pulse, RAMP_STIM_MS[s]):
                raise ValueError(f"{row['abf_file']} sweep {s}: light pulse {pulse} ms, expected {RAMP_STIM_MS[s]}")
            amp[c, s], latency[c, s], trace[c, s] = measure_sweep(abf, s, RAMP_TRACE_WIN_S)
        protocol.append(abf.protocol)
        rate.append(float(abf.dataRate))
        print(f"ramp  {row['abf_file']}  {row['cell_id']}  {row['genotype']}")

    cells = pd.DataFrame({
        "cell_id": md["cell_id"], "retina_id": md["retina_id"], "genotype": md["genotype"],
        "date": md["Date"], "mouse": md["Mouse"], "retina": md["Retina"], "cell": md["Cell"],
        "ra_MOhm": md["Ra"], "cm_pF": pd.to_numeric(md["capacitance"], errors="coerce"),
        "abf_file": md["abf_file"], "protocol": protocol, "sampling_rate_hz": rate,
    })
    return {
        "cells": dataset.table_to_struct(cells),
        "stim_ms": RAMP_STIM_MS,
        "t_s": t,
        "trace_pA": trace,
        "peak_pA": amp,
        "peak_latency_ms": latency,
    }


def bmi_recording_sweeps(group, index):
    """List of (abf, sweep) for one cell plus the sweep indices of each phase."""
    n_ph = BMI_SWEEPS_PER_PHASE
    if len(group) == 1:
        row = group.iloc[0]
        abf = abf_io.load_abf(row["abf_file"], index)
        n = abf.sweepCount
        start, wash = int(row["BMI start sweep"]), int(row["BMI wash sweep"])
        sweeps = [(abf, s) for s in range(n)]
        phases = {"control": range(start - n_ph, start), "bmi": range(wash - n_ph, wash), "wash": range(n - n_ph, n)}
        return sweeps, phases, [row["abf_file"]]

    # cell recorded in two files: before/during BMI ("BMI wash" = NO) and wash ("BMI wash" = YES)
    pre = group[group["BMI wash"].str.upper() == "NO"].iloc[0]
    post = group[group["BMI wash"].str.upper() == "YES"].iloc[0]
    abf_pre, abf_post = abf_io.load_abf(pre["abf_file"], index), abf_io.load_abf(post["abf_file"], index)
    n_pre, n_post = abf_pre.sweepCount, abf_post.sweepCount
    sweeps = [(abf_pre, s) for s in range(n_pre)] + [(abf_post, s) for s in range(n_post)]
    phases = {"control": range(0, n_ph), "bmi": range(n_pre - n_ph, n_pre),
              "wash": range(n_pre + n_post - n_ph, n_pre + n_post)}
    return sweeps, phases, [pre["abf_file"], post["abf_file"]]


def build_bmi(index):
    md = abf_io.read_metadata(SRC / "bmi_metadata.csv")
    t = ipsc.time_axis(BMI_TRACE_WIN_S)
    groups = list(md.groupby("cell_id", sort=False))
    recordings = [bmi_recording_sweeps(g, index) for _, g in groups]
    max_sweeps = max(len(r[0]) for r in recordings)
    n = len(groups)

    trace = np.full((n, max_sweeps, len(t)), np.nan, dtype=np.float32)
    amp = np.full((n, max_sweeps), np.nan)
    latency = np.full((n, max_sweeps), np.nan)
    phase_mask = {p: np.zeros((n, max_sweeps), dtype=np.uint8) for p in ["control", "bmi", "wash"]}
    rows = []

    for c, ((cell_id, g), (sweeps, phases, files)) in enumerate(zip(groups, recordings)):
        for k, (abf, s) in enumerate(sweeps):
            amp[c, k], latency[c, k], trace[c, k] = measure_sweep(abf, s, BMI_TRACE_WIN_S)
        for p, idx in phases.items():
            phase_mask[p][c, list(idx)] = 1
        first = g.iloc[0]
        abf0 = sweeps[0][0]
        rows.append({
            "cell_id": cell_id, "retina_id": first["retina_id"], "genotype": first["genotype"],
            "date": first["Date"], "mouse": first["Mouse"], "retina": first["Retina"], "cell": first["Cell"],
            "ra_MOhm": float(first["Ra"]), "cm_pF": float(first["capacitance"]),
            "abf_files": " + ".join(files), "n_sweeps": len(sweeps),
            "bmi_start_sweep": first["BMI start sweep"], "bmi_wash_sweep": first["BMI wash sweep"],
            "light_pulse_ms": abf_io.light_pulse_ms(abf0, 0), "protocol": abf0.protocol,
            "sampling_rate_hz": float(abf0.dataRate),
        })
        print(f"bmi   {' + '.join(files)}  {cell_id}  {first['genotype']}  sweeps={len(sweeps)}")

    cells = pd.DataFrame(rows)
    cells["bmi_start_sweep"] = pd.to_numeric(cells["bmi_start_sweep"], errors="coerce")
    cells["bmi_wash_sweep"] = pd.to_numeric(cells["bmi_wash_sweep"], errors="coerce")
    return {
        "cells": dataset.table_to_struct(cells),
        "t_s": t,
        "trace_pA": trace,
        "peak_pA": amp,
        "peak_latency_ms": latency,
        "is_control": phase_mask["control"],
        "is_bmi": phase_mask["bmi"],
        "is_wash": phase_mask["wash"],
    }


def read_cumulative_table(genotype):
    df = pd.read_csv(SRC / f"train_10hz_cumulative_amplitude_{genotype}.csv", sep=";", decimal=",", index_col=0)
    rows = []
    for col in df.columns:
        retina_label = re.sub(r"\.\d+$", "", col)          # '270226_1.2' -> '270226_1'
        d = retina_label.split("_")[0]
        rows.append({"genotype": genotype, "retina_id": f"{genotype} {retina_label}",
                     "date": f"{d[:2]}.{d[2:4]}.20{d[4:6]}", "source_column": col})
    cells = pd.DataFrame(rows)
    cells["cell_in_retina"] = cells.groupby("retina_id").cumcount() + 1
    cells["cell_id"] = cells["retina_id"] + " c" + cells["cell_in_retina"].astype(str)
    return cells, df.to_numpy(dtype=float).T


def build_train(index):
    parts = [read_cumulative_table(g) for g in ["WT", "KO"]]
    cells = pd.concat([p[0] for p in parts], ignore_index=True)
    cumulative = np.vstack([p[1] for p in parts])

    # Clampfit/Excel release metrics, one row per cell in the same order as the cumulative tables
    m = pd.read_csv(SRC / "train_10hz_clampfit_metrics.csv", sep=";", decimal=",")
    m = m.loc[:, ~m.columns.str.startswith("Unnamed")]
    m["Genotype"] = m["Genotype"].str.upper()
    m = pd.concat([m[m["Genotype"] == g] for g in ["WT", "KO"]], ignore_index=True)
    if not np.allclose(m["IPSC1_AMP"].to_numpy(), cumulative[:, 0], atol=1e-3):
        raise ValueError("10 Hz metrics rows do not match the cumulative amplitude columns")
    cells["clampfit_ipsc1_pA"] = m["IPSC1_AMP"].to_numpy()
    cells["clampfit_rrp_pA"] = m["RRP"].to_numpy()
    cells["clampfit_pr"] = m["Pr"].to_numpy()
    cells["clampfit_replenishment_pA_per_stim"] = m["REPL_RATE"].to_numpy()

    t = ipsc.time_axis(TRAIN_TRACE_WIN_S)
    examples = {}
    for genotype, fname in TRAIN_EXAMPLES.items():
        abf = abf_io.load_abf(fname, index)
        traces = np.vstack([ipsc.resample(*abf_io.get_sweep(abf, s), TRAIN_TRACE_WIN_S) for s in range(abf.sweepCount)])
        traces -= traces[:, (t >= ipsc.BASELINE_WIN_S[0]) & (t < ipsc.BASELINE_WIN_S[1])].mean(axis=1, keepdims=True)
        examples[genotype] = {"abf_file": fname, "t_s": t, "trace_pA": traces.astype(np.float32)}
        print(f"10hz  {fname}  example {genotype}  sweeps={abf.sweepCount}")

    return {
        "cells": dataset.table_to_struct(cells),
        "stimulus": np.arange(1, cumulative.shape[1] + 1),
        "cumulative_amp_pA": cumulative,
        "example": examples,
    }


def write_raw_file_list(index, used):
    """data/sac_patch_clamp/raw_abf_files.txt: where each raw recording is stored."""
    root = config.RAW_ABF_DIR
    lines = [
        "Raw .abf recordings for Figure 5 e-k (not stored in this repository).",
        f"Location: {root}",
        "Generated by experiments/sac_patch_clamp/build_dataset.py",
        "",
        "protocol\tpanels\tgenotype\tcell_id\tpath (relative to location)",
    ]
    lines += [f"{p}\t{pan}\t{g}\t{c}\t{index[f].relative_to(root)}" for p, pan, g, c, f in used]

    # 10 Hz cells: amplitudes were measured in Clampfit and the per-cell file is not recorded in the
    # source tables. All 10 Hz recordings on the recording days are listed as candidates.
    days = sorted({f[:10] for *_, f in used})
    cand = []
    for name in sorted(index):
        if name[:10] in days and name not in {u[-1] for u in used}:
            if pyabf.ABF(str(index[name]), loadData=False).protocol == TRAIN_PROTOCOL:
                cand.append(name)
    lines += ["", "10 Hz train recordings on the same days (Fig 5 j-k amplitudes measured in Clampfit;",
              "the file of each analysed cell is not recorded in the source tables):"]
    lines += [f"10hz\t5j,5k\t?\t?\t{index[n].relative_to(root)}" for n in cand]
    (config.DATA_DIR / "raw_abf_files.txt").write_text("\n".join(lines) + "\n")


def main():
    index = abf_io.index_abf_files(config.RAW_ABF_DIR)
    ramp = build_ramp(index)
    bmi = build_bmi(index)
    train = build_train(index)

    info = {
        "title": "SAC -> SAC optogenetic IPSCs, Iglon5 WT vs KO (Figure 5 e-k)",
        "mouse_line": "ChAT-IRES-Cre; Ai32 (ChR2-YFP); Iglon5 WT (+/+) or KO (-/-)",
        "created": date.today().isoformat(),
        "units": "current pA, time s, latency ms, light pulse ms, Ra MOhm, Cm pF",
        "ipsc_measurement": (f"baseline = mean current {ipsc.BASELINE_WIN_S[0]}-{ipsc.BASELINE_WIN_S[1]} s; "
                             f"peak = max of baseline-corrected current {ipsc.PEAK_WIN_S[0]}-{ipsc.PEAK_WIN_S[1]} s; "
                             f"latency from light onset at {ipsc.STIM_ON_S} s. Traces resampled to "
                             f"{ipsc.TRACE_FS_HZ} Hz; peaks measured on the native sampling."),
        "ramp": (f"Cells with Ra <= {RA_MAX_MOHM} MOhm; repeated recordings of a cell: last one kept. "
                 "trace_pA/peak_pA are [cell x sweep (x time)]; sweep k has light pulse stim_ms(k)."),
        "bmi": (f"Phases: {BMI_SWEEPS_PER_PHASE} sweeps each. control = sweeps before BMI start, "
                "bmi = sweeps before wash start, wash = last sweeps of the recording. "
                "is_control/is_bmi/is_wash are [cell x sweep] masks; sweeps beyond n_sweeps are NaN. "
                "Cells recorded in two files have their sweeps concatenated in file order."),
        "train_10hz": ("cumulative_amp_pA [cell x stimulus]: cumulative IPSC amplitude over 30 pulses at 10 Hz, "
                       "measured in Clampfit. clampfit_* columns: release metrics from the original analysis. "
                       "example: all sweeps of the two example cells (Fig 5i), baseline corrected."),
    }
    config.DATA_DIR.mkdir(parents=True, exist_ok=True)
    dataset.save(config.DATASET_PATH, {"info": info, "ramp": ramp, "bmi": bmi, "train_10hz": train})
    print(f"\nSaved {config.DATASET_PATH} ({config.DATASET_PATH.stat().st_size / 1e6:.1f} MB)")

    def used_rows(protocol, panels, struct, files_key):
        c = struct["cells"]
        out = []
        for g, cid, files in zip(c["genotype"], c["cell_id"], c[files_key]):
            out += [(protocol, panels, g, cid, f) for f in files.split(" + ")]
        return out
    used = used_rows("ramp", "5g,5h", ramp, "abf_file") + used_rows("bmi", "5e,5f", bmi, "abf_files")
    used += [("10hz", "5i", g, "example", f) for g, f in TRAIN_EXAMPLES.items()]
    write_raw_file_list(index, used)
    print(f"Wrote {config.DATA_DIR / 'raw_abf_files.txt'}")


if __name__ == "__main__":
    main()
