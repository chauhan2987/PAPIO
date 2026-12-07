#!/usr/bin/env python3
# Author : Pankaj Chauhan
# Purpose: Supplementary figure comparing the four somatic callers with the Mutect2-anchored and
#          union consensus on SEQC2 valid1 (main score), separately for SNVs and indels:
#          (A) SNV and (B) indel UpSet of caller overlaps split TP/FP with consensus retention,
#          (C) Venn of both consensus sets and the truth per variant type, (D) recall/precision/F1.
# Input  : consensus_sets.tsv.gz written by consensus_sets.sh
# Usage  : python3 make_figS_consensus.py consensus_sets.tsv.gz [-o output_prefix]
#          writes a PDF (default) or PNG, chosen by the extension of -o (e.g. -o FigureS_consensus.png); default prefix FigureS_consensus
# Needs  : python3 with pandas, numpy, matplotlib

import sys, os, logging
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from papio_style import (INK, INK2, GREY, GRID, BAND, TRUE, FALSE, ANCHORED, UNION, FS_LETTER, FS_TITLE,
                         FS_BODY, FS_TICK, FS_SMALL, fig_letter, save)

###### GLOBAL VARIABLES
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
args = [a for a in sys.argv[1:] if a != "-o"]
if not args:
    sys.exit("usage: make_figS_consensus.py consensus_sets.tsv.gz [-o output_prefix]")
IN, PREFIX = args[0], (args[1] if len(args) > 1 else "FigureS_consensus")

TP, FP, FN = TRUE, FALSE, GREY
MUTED = INK2
CALLERS = ["Mutect2", "Strelka2", "MuSE", "VarScan2"]
CONS = ["Mutect2-anchored", "Union"]
TYPES = {"SNV": "SNVs", "indel": "Indels"}

d = pd.read_csv(IN, sep="\t")


##### Functions
def sets_for(typ):
    """call sets and truth for one variant type"""
    x = d[d.type == typ]
    calls = x[x.status != "FN"]
    S = {s: set(calls[calls.set == s].variant) for s in CALLERS + CONS}
    truth = set(x[(x.set == "Mutect2") & (x.status != "FP")].variant)
    return S, truth


def intersections(S, truth, callers):
    allv = set().union(*[S[c] for c in callers])
    g = {}
    for v in allv:
        k = tuple(int(v in S[c]) for c in callers)
        e = g.setdefault(k, dict(tp=0, fp=0, atp=0, afp=0, utp=0, ufp=0))
        t = "tp" if v in truth else "fp"
        e[t] += 1
        if v in S["Mutect2-anchored"]: e["a" + t] += 1
        if v in S["Union"]:            e["u" + t] += 1
    g = pd.DataFrame([dict(k=k, deg=sum(k), **e) for k, e in g.items()])
    g["n"] = g.tp + g.fp
    return g.sort_values(["deg", "n"], ascending=[False, False]).reset_index(drop=True)


def upset(fig, top, typ, letter):
    """UpSet panel: bars (TP/FP), caller matrix, consensus retention rows, per-caller set sizes"""
    S, truth = sets_for(typ)
    callers = [c for c in CALLERS if S[c]]                       # MuSE has no indel calls
    g = intersections(S, truth, callers)
    N, nc = len(g), len(callers)
    L, W = 0.255, 0.725
    hb, hm = 0.145, 0.023 * (nc + 3)                              # bar and matrix heights
    axB = fig.add_axes([L, top - hb, W, hb])
    axM = fig.add_axes([L, top - hb - 0.004 - hm, W, hm])
    rowh = hm / (nc + 3)
    axS = fig.add_axes([0.035, top - hb - 0.004 - rowh * nc, 0.105, rowh * nc])

    ymax = g.n.max() * 1.32
    x = np.arange(N)
    axB.bar(x, g.tp, 0.66, color=TP, edgecolor="white", linewidth=0.5, label="True positive")
    axB.bar(x, g.fp, 0.66, bottom=g.tp, color=FP, edgecolor="white", linewidth=0.5, label="False positive")
    for i, t in g.iterrows():
        axB.text(i, t.n + ymax * 0.015, f"{t.tp}\n{t.fp}", ha="center", va="bottom", fontsize=FS_SMALL,
                 linespacing=1.05, color=INK)
    axB.set_xlim(-0.6, N - 0.4); axB.set_ylim(0, ymax)
    axB.set_xticks([]); axB.set_ylabel("PASS calls in intersection")
    for s in ("top", "right", "bottom"): axB.spines[s].set_visible(False)
    axB.yaxis.grid(True, color=GRID, linewidth=0.5); axB.set_axisbelow(True)
    split = (g.deg >= 2).sum() - 0.5
    axB.axvline(split, color=MUTED, lw=0.6, ls=(0, (3, 2)))
    axB.text(split - 0.15, ymax, "≥ 2 callers", ha="right", va="top", color=MUTED, fontsize=FS_TICK)
    axB.text(split + 0.15, ymax, "1 caller", ha="left", va="top", color=MUTED, fontsize=FS_TICK)
    axB.set_title(f"{TYPES[typ]} ({len(truth):,} truth)", loc="left", pad=2)

    ylab = callers + ["", "Final calls, Mutect2-anchored", "Final calls, union"]
    ny = len(ylab)
    axM.set_xlim(-0.6, N - 0.4); axM.set_ylim(ny - 0.5, -0.5); axM.axis("off")
    for j in range(0, nc, 2):
        axM.add_patch(Rectangle((-0.6, j - 0.5), N + 0.2, 1, color=BAND, lw=0, zorder=0))
    for i, t in g.iterrows():
        on = [j for j in range(nc) if t.k[j]]
        axM.scatter([i] * nc, range(nc), s=16, color=GRID, zorder=2, lw=0)
        axM.plot([i, i], [min(on), max(on)], color=INK, lw=1.0, zorder=2)
        axM.scatter([i] * len(on), on, s=16, color=INK, zorder=3, lw=0)
        for jj, (a, b) in zip((nc + 1, nc + 2), ((t.atp, t.afp), (t.utp, t.ufp))):
            txt = "–" if a + b == 0 else f"{a}\n{b}"
            axM.text(i, jj, txt, ha="center", va="center", fontsize=FS_SMALL, linespacing=1.05,
                     color=INK if a + b else MUTED)
    for j, lab in enumerate(ylab):
        if lab:
            axM.text(-0.9, j, lab, ha="right", va="center", fontsize=FS_BODY if j < nc else 6.5,
                     color=INK if j < nc else MUTED)
    axM.plot([-0.6, N - 0.4], [nc + 0.5, nc + 0.5], color=GRID, lw=0.6)

    tpc = [len(S[c] & truth) for c in callers]; fpc = [len(S[c] - truth) for c in callers]
    yy = np.arange(nc)
    axS.barh(yy, tpc, 0.62, color=TP, edgecolor="white", linewidth=0.5)
    axS.barh(yy, fpc, 0.62, left=tpc, color=FP, edgecolor="white", linewidth=0.5)
    xmax = max(t + f for t, f in zip(tpc, fpc)) * 1.1
    axS.set_ylim(nc - 0.5, -0.5); axS.set_yticks([]); axS.set_xlim(xmax, 0)
    axS.locator_params(axis="x", nbins=3); axS.tick_params(axis="x", labelsize=6)
    axS.set_title("PASS calls per caller", fontsize=FS_TICK, pad=3)
    for s in ("top", "left", "right"): axS.spines[s].set_visible(False)
    if len(callers) < len(CALLERS):
        miss = ", ".join(c for c in CALLERS if c not in callers)
        axM.text(-0.9, nc + 2.9, f"{miss} does not call indels", ha="right", va="center",
                 fontsize=FS_SMALL, color=MUTED, style="italic")
    fig.text(0.015, top + 0.005, letter, fontsize=FS_LETTER, fontweight="bold")


def venn(ax, typ):
    """anchored ⊂ union, overlapped with the truth (schematic)"""
    S, truth = sets_for(typ)
    A, U = S["Mutect2-anchored"], S["Union"]
    ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-2.2, 2.4); ax.set_ylim(-1.75, 1.95)
    ax.add_patch(Circle((-0.55, 0), 1.45, fc=UNION, alpha=0.12, ec=UNION, lw=0.9))
    ax.add_patch(Circle((-0.80, 0), 0.95, fc=ANCHORED, alpha=0.12, ec=ANCHORED, lw=0.9))
    ax.add_patch(Circle((0.65, 0), 1.45, fc=FN, alpha=0.10, ec=INK2, lw=0.9, ls=(0, (3, 2))))
    for xy, s in (((-0.20, 0.0), f"{len(A & truth)} TP"), ((-1.35, 0.0), f"{len(A - truth)} FP"),
                  ((0.25, 1.05), f"{len((U - A) & truth)} TP"), ((-1.10, -1.20), f"{len((U - A) - truth)} FP"),
                  ((1.45, 0.0), f"{len(truth - U)} FN")):
        ax.text(*xy, s, ha="center", va="center", fontsize=FS_TICK, color=INK)
    ax.text(-1.55, 1.45, "Union", ha="center", fontsize=FS_BODY, color=UNION, fontweight="bold")
    ax.text(-0.80, 0.68, "Mutect2-\nanchored", ha="center", va="center", fontsize=FS_SMALL,
            color=ANCHORED, fontweight="bold", linespacing=1.0)
    ax.text(1.55, 1.45, "Truth", ha="center", fontsize=FS_BODY, color=INK2, fontweight="bold")
    ax.set_title(TYPES[typ], loc="center", pad=0)


def met(s, typ):
    x = d[(d.set == s) & (d.type == typ)]
    tp, fp, fn = [(x.status == k).sum() for k in ("TP", "FP", "FN")]
    if tp + fp == 0: return None
    rec, pre = tp / (tp + fn), tp / (tp + fp)
    return rec, pre, 2 * pre * rec / (pre + rec)


##### Main Script
fig = plt.figure(figsize=(6.5, 8.0))
upset(fig, 0.95, "SNV", "A")
upset(fig, 0.615, "indel", "B")
fig.legend(handles=[Rectangle((0, 0), 1, 1, color=TP), Rectangle((0, 0), 1, 1, color=FP)],
           labels=["True positive (TP)", "False positive (FP)"], loc="upper right",
           bbox_to_anchor=(0.98, 0.995), ncol=2, frameon=False, fontsize=FS_TICK, handlelength=1.0,
           handleheight=0.8, columnspacing=1.2)
fig.text(0.255, 0.983, "Numbers above bars and in final-call rows: TP over FP", fontsize=FS_SMALL, color=MUTED)

# C: Venns
for k, typ in enumerate(("SNV", "indel")):
    venn(fig.add_axes([0.01 + k * 0.225, 0.075, 0.225, 0.215]), typ)
fig.text(0.235, 0.07, "Schematic; areas not to scale", ha="center", fontsize=FS_SMALL, color=MUTED)
fig.text(0.015, 0.305, "C", fontsize=FS_LETTER, fontweight="bold")

# D: metrics
sets = CALLERS + CONS
MC = {"Recall": "o", "Precision": "s", "F1": "D"}
MCOL = {"Recall": INK, "Precision": GREY, "F1": INK}
for k, typ in enumerate(("SNV", "indel")):
    ax = fig.add_axes([0.605 + k * 0.19, 0.06, 0.155, 0.235])
    for i, s in enumerate(sets):
        m = met(s, typ)
        if m is None:
            ax.text(0.5, i, "no calls", ha="center", va="center", fontsize=FS_SMALL, color=MUTED); continue
        ax.plot([min(m), max(m)], [i, i], color=GRID, lw=1.0, zorder=1)
        for name, v in zip(MC, m):
            open_ = name == "Recall"
            ax.scatter(v, i, marker=MC[name], s=18, facecolor="white" if open_ else MCOL[name],
                       edgecolor=MCOL[name] if open_ else "white", linewidth=0.9 if open_ else 0.5,
                       zorder=3 if open_ else 4, clip_on=False)
        ax.text(1.03, i, f"{m[2]:.2f}", ha="left", va="center", fontsize=FS_SMALL, color=INK)
    ax.axhspan(3.5, 5.5, color=BAND, zorder=0, lw=0)
    ax.set_ylim(len(sets) - 0.5, -0.5); ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0", "", "0.5", "", "1"], fontsize=FS_SMALL)
    ax.set_yticks(range(len(sets))); ax.set_yticklabels(sets if k == 0 else [], fontsize=FS_TICK)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.grid(True, color=GRID, lw=0.5); ax.set_axisbelow(True)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.set_title(TYPES[typ], loc="left", pad=4)
    ax.text(1.03, -0.75, "F1", ha="left", fontsize=FS_SMALL, color=MUTED)
handles = [Line2D([], [], marker=MC[n], ls="", markersize=4.5, label=n, markerfacecolor="white" if n == "Recall" else MCOL[n],
                  markeredgecolor=MCOL[n]) for n in MC]
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.76, 0.0), ncol=3, frameon=False,
           fontsize=FS_TICK, handletextpad=0.3, columnspacing=1.2)
fig.text(0.47, 0.305, "D", fontsize=FS_LETTER, fontweight="bold")

save(fig, PREFIX)
print("set\ttype\trecall\tprecision\tF1")
for s in sets:
    for t in ("SNV", "indel"):
        m = met(s, t)
        print(s, t, *(["NA"] * 3 if m is None else [f"{v:.4f}" for v in m]), sep="\t")