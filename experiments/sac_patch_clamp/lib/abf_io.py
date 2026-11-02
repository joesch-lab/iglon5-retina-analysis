"""Locate and read .abf recordings listed in the experiment metadata."""
import re
from pathlib import Path

import pandas as pd
import pyabf


def read_metadata(path):
    """Read a ';'-separated metadata sheet and harmonise its columns.

    Adds: genotype (WT/KO), abf_file (YYYY_MM_DD_NNNN.abf), retina_id, cell_id.
    """
    md = pd.read_csv(path, sep=";", encoding="utf-8")
    md = md.loc[:, ~md.columns.str.startswith("Unnamed")].copy()
    md.columns = md.columns.str.strip()
    md["genotype"] = md["genotype"].astype(str).str.strip().str.upper()
    md["abf_file"] = [abf_filename(d, n) for d, n in zip(md["Date"], md["File_number"])]
    md["retina_id"] = md["Date"].astype(str) + " | M" + md["Mouse"].astype(str) + " R" + md["Retina"].astype(str)
    md["cell_id"] = md["retina_id"] + " " + md["Cell"].astype(str)
    return md


def abf_filename(date, file_number):
    """'24.11.2025', '“0002”' -> '2025_11_24_0002.abf'."""
    day, month, year = str(date).strip().split(".")
    digits = re.sub(r"\D", "", str(file_number))
    return f"{year}_{month}_{day}_{int(digits):04d}.abf"


def index_abf_files(root):
    """Map file name -> full path for every .abf below root (names are unique)."""
    index = {}
    for p in Path(root).rglob("*.abf"):
        if p.name in index:
            raise ValueError(f"Duplicate ABF name {p.name}: {index[p.name]} and {p}")
        index[p.name] = p
    return index


def load_abf(name, index):
    if name not in index:
        raise FileNotFoundError(f"{name} not found under the raw ABF folder")
    return pyabf.ABF(str(index[name]))


def get_sweep(abf, sweep):
    """Return time (s) and current (pA) of one sweep."""
    abf.setSweep(sweep)
    return abf.sweepX.copy(), abf.sweepY.copy()


def light_pulse_ms(abf, sweep):
    """Duration (ms) of the digital output pulse (opto LED) in one sweep."""
    abf.setSweep(sweep)
    ep = abf.sweepEpochs
    samples = sum(ep.p2s[k] - ep.p1s[k] for k in range(len(ep.types)) if ep.digitalStates[k][0] == 1)
    return round(samples / abf.dataRate * 1000, 3)


def describe(abf):
    return {"protocol": abf.protocol, "sampling_rate_hz": float(abf.dataRate),
            "n_sweeps": int(abf.sweepCount), "sweep_length_s": float(abf.sweepLengthSec)}
