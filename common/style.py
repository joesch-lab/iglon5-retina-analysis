"""Plot style shared by every figure script (merged from the former per-experiment lib/style.py files)."""
import matplotlib as mpl
import numpy as np

GENOTYPES = ["WT", "KO"]
COLORS = {"WT": "black", "KO": "#900000"}
SD_COLORS = {"WT": "#737373", "KO": "#654949"}
LIGHT_COLOR = "lightskyblue"

# ED14 gabazine
CONTROL_COLOR = "black"
GABAZINE_COLOR = "0.5"
# MATLAB lines() colours, one per PD group (right, up, left, down)
PD_GROUP_COLORS = ["#0072BD", "#D95319", "#7E2F8E", "#EDB120"]


def setup():
    mpl.rcParams.update({
        "pdf.fonttype": 42,          # editable text in Affinity/Illustrator
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def stars(p):
    return "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"


def matlab_lines(n):
    """MATLAB lines() colour order, repeated."""
    base = np.array([[0, 0.447, 0.741], [0.85, 0.325, 0.098], [0.929, 0.694, 0.125], [0.494, 0.184, 0.556],
                     [0.466, 0.674, 0.188], [0.301, 0.745, 0.933], [0.635, 0.078, 0.184]])
    return base[np.arange(n) % len(base)]


def stimulus_axes(fig, ax, stim, height=0.08, gap=0.05, labelpad=9):
    """Chirp stimulus trace under a time axis (x in seconds)."""
    pos = ax.get_position()
    ax.xaxis.labelpad = labelpad
    sax = fig.add_axes([pos.x0, pos.y0 - gap - height * pos.height, pos.width, height * pos.height])
    w = np.asarray(stim["chirp_waveform"], float)
    sax.plot(np.arange(len(w)) / stim["chirp_waveform_rate_hz"], w, color="0.4", lw=0.4)
    sax.set_xlim(ax.get_xlim())
    sax.axis("off")
    return sax
