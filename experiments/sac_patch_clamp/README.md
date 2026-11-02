# SAC → SAC patch clamp (Figure 5 e–k)

Whole-cell voltage-clamp recordings from SACs during optogenetic stimulation of SACs
(ChAT-IRES-Cre; Ai32-ChR2-YFP; *Iglon5* WT or KO). The light pulse is delivered at 500 ms.

| Panel | What | Script | Data (`sac_patch_clamp.mat`) | Statistics |
|---|---|---|---|---|
| 5e | Average IPSC at baseline, in BMI, after wash | `figures/fig5_ef_bmi.py` | `bmi` | — |
| 5f | Peak IPSC per retina per phase | `figures/fig5_ef_bmi.py` | `bmi` | Wilcoxon signed-rank (baseline > BMI); Mann–Whitney U on % block |
| 5g | Average IPSC at 0.58 ms pulse; input–output curve | `figures/fig5_gh_ramp.py` | `ramp` | — |
| 5h | Peak amplitude and latency (last 3 sweeps) | `figures/fig5_gh_ramp.py` | `ramp` | Mann–Whitney U, retina means |
| 5i | Example 10 Hz trains | `figures/fig5_ijk_10hz.py` | `train_10hz.example` | — |
| 5j | Cumulative IPSC amplitude | `figures/fig5_ijk_10hz.py` | `train_10hz` | — |
| 5k | RRP, Pr, replenishment rate | `figures/fig5_ijk_10hz.py` | `train_10hz` | Mann–Whitney U, retina means |

Outputs go to `output/fig5/`: one PDF per panel, plus a `*_stats.csv` (test, n, statistic, p)
and a `*_source_data.csv` with the values plotted.

## Running

```bash
python -m venv .venv && .venv/bin/pip install -e .
.venv/bin/python experiments/sac_patch_clamp/figures/fig5_ef_bmi.py
.venv/bin/python experiments/sac_patch_clamp/figures/fig5_gh_ramp.py
.venv/bin/python experiments/sac_patch_clamp/figures/fig5_ijk_10hz.py
```

The figure scripts only read `data/sac_patch_clamp/sac_patch_clamp.mat`.

## Rebuilding the dataset from the raw recordings

`build_dataset.py` reads the raw `.abf` files (listed in `data/sac_patch_clamp/raw_abf_files.txt`,
not included in this repository) and the tables in `data/sac_patch_clamp/source_tables/`:

| Source table | Content |
|---|---|
| `ramp_metadata.csv` | ramp recordings: date, mouse, retina, cell, Ra, Cm, genotype, file number |
| `bmi_metadata.csv` | BMI recordings, sweep at which BMI and wash started |
| `train_10hz_cumulative_amplitude_{WT,KO}.csv` | cumulative IPSC amplitude per stimulus, measured in Clampfit; column = cell, label = date_retina |
| `train_10hz_clampfit_metrics.csv` | IPSC1, RRP, Pr, replenishment from the original analysis (same cell order) |

Needs the raw-data extras (`.venv/bin/pip install -e ".[raw]"`):

```bash
IGLON5_PATCH_ABF_DIR="/path/to/Patching Data" .venv/bin/python experiments/sac_patch_clamp/build_dataset.py
```

Analysis choices:
- IPSC baseline: mean current 450–500 ms; peak: maximum 500–600 ms (`lib/ipsc.py`).
- Ramp: 29 sweeps, light pulse 0.02–0.58 ms in 0.02 ms steps (checked against each file's protocol);
  cells with Ra ≤ 20 MΩ; for cells recorded twice the last recording is used.
- BMI: 3 sweeps per phase — before BMI onset, before wash onset, end of recording.
- 10 Hz: line fit to the cumulative amplitude of stimuli 26–30; RRP = y-intercept,
  replenishment = slope, Pr = IPSC1 / RRP (`lib/release.py`).

## Reading the dataset

Python: `scipy.io.loadmat("sac_patch_clamp.mat", simplify_cells=True)` (or `lib/dataset.py`).
MATLAB: `S = load("sac_patch_clamp.mat")`. Each experiment has a `cells` table (struct of columns)
and arrays indexed `[cell x sweep (x time)]`; `info` describes every field.
