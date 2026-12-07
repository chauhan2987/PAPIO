#!/usr/bin/env python3
# Author : Pankaj Chauhan
# Purpose: One style for every PAPIO figure (make_figures.py, benchmark_plots.py, make_figS_consensus.py;
#          make_fig1.py copies the same colours): palette, fonts, sizes, panel letters and saving.
#          Imported by the plotting scripts; keep it in the same folder as them.

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

###### GLOBAL VARIABLES
MM = 1 / 25.4
MAX_W, MAX_H = 165 * MM, 203 * MM          # Cell Press maximum figure size: 6.5 x 8 in
W = MAX_W                                  # full width

# Palette: colour families carry meaning (germline cool greens/teals, somatic warm, RNA blue, QC grey);
# neighbouring lines in Figure 1 stay distinct under colour-vision deficiency
BLUE, RED, GREEN, TEAL = "#2F67B1", "#B83A2E", "#00805A", "#2DBFA5"
AMBER, PLUM, ROSE = "#E39A2D", "#7B3F98", "#C26A8A"
VIOLET, ORANGE = PLUM, AMBER               # aliases used by older code
INK, INK2, GREY, GRID, BAND = "#191919", "#666666", "#9A9A9A", "#E7E7E7", "#F4F4F4"
LIGHT = ["#2F67B1", "#6E95CF", "#AFC6E6", "#DCE7F4"]          # blue steps, dark to light
GREYS = ["#5E5E5E", "#878787", "#ADADAD", "#D3D3D3"]
LINES = dict(qc=GREY, gsnv=GREEN, gsv=TEAL, ssnv=RED, scnv=AMBER, ssv=PLUM, msi=ROSE, rna=BLUE)   # Figure 1

# Meaning of each colour, the same in every figure
TRUE, FALSE = BLUE, RED                    # true / false calls, recovered events
TUMOR, NORMAL = RED, BLUE                  # samples
GAIN, LOSS = RED, BLUE                     # copy number
MINOR = PLUM                               # minor-allele copy number
CALLER = {"Mutect2": GREEN, "Strelka2": PLUM, "MuSE": AMBER, "VarScan2": ROSE}
ANCHORED, UNION = GREEN, AMBER             # consensus modes (anchored on Mutect2)
SEQ = LinearSegmentedColormap.from_list("papio_blue", ["#DCE7F4", "#AFC6E6", "#6E95CF", "#2F67B1", "#1D3F70"])

# Font sizes (pt): nothing below 6
FS_LETTER, FS_TITLE, FS_BODY, FS_TICK, FS_SMALL = 9, 7.5, 7, 6.5, 6

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": FS_BODY, "axes.titlesize": FS_TITLE, "axes.labelsize": FS_BODY,
    "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK, "legend.fontsize": FS_TICK,
    "legend.title_fontsize": FS_TICK, "legend.frameon": False,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelcolor": INK, "ytick.labelcolor": INK, "axes.titlelocation": "left",
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",                 # text stays editable
    "savefig.bbox": "tight", "savefig.pad_inches": 0.04})


##### Functions
def letter(ax, s, x=-0.16, y=1.04):
    """panel letter: bold capital, top left"""
    ax.text(x, y, s, transform=ax.transAxes, fontsize=FS_LETTER, fontweight="bold", va="bottom", ha="left")


def fig_letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=FS_LETTER, fontweight="bold", va="bottom", ha="left")


def save(fig, name):
    """write the figure as PDF (vector, editable text) or PNG (300 dpi), chosen by the extension of -o:
    -o Figure2.png -> PNG;  -o Figure2.pdf or -o Figure2 -> PDF. Also reports the final size."""
    import os, sys
    base, ext = os.path.splitext(name)
    ext = ext.lower().lstrip(".")
    if ext not in ("pdf", "png"):
        base, ext = name, "pdf"
    bb = fig.get_tightbbox(fig.canvas.get_renderer()).padded(plt.rcParams["savefig.pad_inches"])
    if bb.width > MAX_W + 0.01 or bb.height > MAX_H + 0.01:
        print(f"WARNING: {base} is {bb.width / MM:.0f} x {bb.height / MM:.0f} mm; Cell Press maximum is 165 x 203 mm")
    else:
        print(f"{base}: {bb.width / MM:.0f} x {bb.height / MM:.0f} mm (within 165 x 203 mm)")
    out = f"{base}.{ext}"
    try:
        fig.savefig(out, dpi=300)
    except OSError as e:
        sys.exit(f"\nERROR: cannot write {out} in {os.getcwd()} ({e})\n")
    plt.close(fig)
    print(f"wrote {os.path.abspath(out)}")