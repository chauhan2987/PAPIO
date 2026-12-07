#!/usr/bin/env python3
"""
benchmark_plots.py - benchmark figures for the PAPIO protocol, drawn from the tables
the README 9.4 benchmark already writes. No VCF parsing: every number in a figure is a
number in these tables, so text, tables and figures cannot disagree.

  somatic   somatic_metrics.tsv                             -> Figure3 (somatic accuracy, SEQC2)
  combined  germline_metrics.tsv + fusion_truth_result.tsv  -> Figure5 (germline HG002, fusions HCC1395)

usage:
  python3 benchmark_plots.py somatic  --somatic  $OUT_S/benchmark/somatic_metrics.tsv  [-o Figure3]
  python3 benchmark_plots.py combined --germline $OUT_G/benchmark/germline_metrics.tsv \
                                      --fusion   fusion_truth_result.tsv                [-o Figure5]

Metrics tables: columns callset type truth TP FP FN recall precision F1 [TP_call] (count_metrics output);
TP is the truth-side count; precision is computed from call-side counts (TP_call, FP).
Panel F (SNV recall by truth VAF) reads vcfeval_final_pass_main/ next to somatic_metrics.tsv.
Output: PDF (default) or PNG, chosen by the extension of -o (e.g. -o Figure3.png). Needs pandas + matplotlib.
"""
import argparse, os, re, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from papio_style import (W, MM, INK, INK2, GREY, GRID, BAND, TRUE, FALSE, CALLER, LIGHT, GREYS, FS_SMALL,
                         letter, save)

BLUE, VERM = TRUE, FALSE                           # true / false (shared meaning in all figures)
CALLERS = [("mutect2_pass", "Mutect2", CALLER["Mutect2"], "o"), ("strelka2_pass", "Strelka2", CALLER["Strelka2"], "s"),
           ("muse_pass", "MuSE", CALLER["MuSE"], "^"), ("varscan_pass", "VarScan2", CALLER["VarScan2"], "v")]
STAGES = [("mutect2_raw", "Mutect2\nall calls"), ("mutect2_pass", "Filter-\nMutectCalls"),
          ("consensus_pass", "Consensus\n(≥ 2 callers)"), ("final_pass", "Support\nfilter (final)")]


def die(msg):
    sys.exit(f"ERROR: {msg}")


def read_metrics(path):
    if not os.path.isfile(path):
        die(f"file not found: {path}")
    t = pd.read_csv(path, sep=r"\s+")
    need = {"callset", "type", "truth", "TP", "FP", "FN", "recall", "precision", "F1"}
    if need - set(t.columns):
        die(f"{path} lacks columns {sorted(need - set(t.columns))}")
    # internal consistency: truth = TP + FN, recall = TP / truth (and precision = TP_call / (TP_call + FP))
    bad = t[(t.truth != t.TP + t.FN) | ((t.truth > 0) & ((t.recall - t.TP / t.truth.clip(lower=1)).abs() > 0.0006))]
    if "TP_call" in t.columns:
        n = (t.TP_call + t.FP).clip(lower=1)
        bad = pd.concat([bad, t[((t.TP_call + t.FP) > 0) & ((t.precision - t.TP_call / n).abs() > 0.0006)]])
    if len(bad):
        die(f"{path}: rows whose counts and rates disagree (re-run count_metrics):\n{bad.drop_duplicates().to_string(index=False)}")
    return t


def row(t, callset, vtype):
    r = t[(t.callset == callset) & (t.type == vtype)]
    if len(r) != 1:
        die(f"expected one row for {callset} / {vtype}, found {len(r)}")
    return r.iloc[0]


def vaf_values(path, vtype="snv", key="TVAF"):
    """INFO/<key> of each SNV (REF and ALT one base) or indel record in a vcfeval output VCF"""
    import gzip
    vals = []
    with gzip.open(path, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.split("\t", 8)
            snv = len(f[3]) == 1 and all(len(x) == 1 for x in f[4].split(","))
            if snv != (vtype == "snv"):
                continue
            m = re.search(rf"(?:^|;){key}=([^;]+)", f[7])
            if m:
                vals.append(float(m.group(1).split(",")[0]))
    return vals


# ======================================================================== somatic
def pr_panel(ax, t, vtype, title):
    """precision-recall of each caller's PASS calls and of the PAPIO steps (main scoring)"""
    pts = []
    for cs, name, col, mk in CALLERS:
        r = row(t, f"{cs}_main", vtype)
        if r.TP + r.FP == 0:                               # e.g. MuSE does not call indels
            continue
        pts.append((r.recall, r.precision, name, col, mk, 5.5, "caller"))
    for cs, name, mk, ms in (("consensus_pass_main", "Consensus", "D", 6), ("final_pass_main", "PAPIO final", "D", 7)):
        r = row(t, cs, vtype)
        pts.append((r.recall, r.precision, name, INK, mk, ms, "papio" if "final" in cs else "cons"))
    lo_x = max(0, np.floor((min(p[0] for p in pts) - 0.05) * 10) / 10)
    lo_y = max(0, np.floor((min(p[1] for p in pts) - 0.05) * 10) / 10)
    r_ = np.linspace(0.001, 1, 400)
    for f1 in (0.2, 0.4, 0.6, 0.8, 0.9):                   # iso-F1 curves
        p_ = f1 * r_ / (2 * r_ - f1)
        ok = (p_ > lo_y) & (p_ <= 1) & (r_ >= lo_x)
        if ok.sum() > 2 and r_[np.where(ok)[0][-1]] > 0.97:   # draw only curves that reach the right edge,
            ax.plot(r_[ok], p_[ok], color=GRID, lw=0.7, zorder=0)  # where they are labelled
            i = np.where(ok)[0][-1]
            if True:
                ax.text(r_[i], p_[i], f" F1 {f1:g}", fontsize=FS_SMALL, color=INK2, va="center", ha="left")
    for x, y, name, col, mk, ms, kind in pts:
        face = "white" if kind == "cons" else col
        ax.plot(x, y, mk, ms=ms, mfc=face, mec=col if kind != "cons" else INK, mew=1.0, zorder={"caller": 5, "cons": 4, "papio": 3}[kind],
                clip_on=False, label=f"{name}: {x + 1e-9:.3f} / {y + 1e-9:.3f}")
    ax.set_xlim(lo_x, 1.0); ax.set_ylim(lo_y, 1.0)
    ax.set_xlabel("Recall"); ax.set_ylabel("Precision")
    ax.set_title(f"{title} ({int(row(t, 'final_pass_main', vtype).truth):,} truth)", loc="left")
    order = {"PAPIO final": 0, "Consensus": 1, "Mutect2": 2, "Strelka2": 3, "MuSE": 4, "VarScan2": 5}
    h, l = ax.get_legend_handles_labels()
    hl = sorted(zip(h, l), key=lambda z: order[z[1].split(":")[0]])
    ax.legend([z[0] for z in hl], [z[1] for z in hl], loc="upper left", bbox_to_anchor=(-0.02, -0.24), ncol=2,
              title="Recall / precision", title_fontsize=6.5, alignment="left", columnspacing=1.0,
              handletextpad=0.3, fontsize=6.2)


def stage_panel(ax, t, vtype, title):
    """true and false calls left after each step (log scale)"""
    x = np.arange(len(STAGES))
    tp = [int(row(t, f"{cs}_main", vtype).TP) for cs, _ in STAGES]
    fp = [int(row(t, f"{cs}_main", vtype).FP) for cs, _ in STAGES]
    for y, col, mk, lab in ((tp, BLUE, "o", "Truth variants found"), (fp, VERM, "s", "False calls")):
        ax.plot(x, np.maximum(y, 0.8), "-", color=col, lw=1.6, zorder=2)
        ax.plot(x, np.maximum(y, 0.8), mk, ms=5, color=col, mec="white", mew=0.6, zorder=3, label=lab)
    for xi, a_, b_ in zip(x, tp, fp):
        for v, other in ((a_, b_), (b_, a_)):
            up = v >= other
            ax.text(xi, max(v, 0.8) * (1.6 if up else 0.6), f"{v:,}", ha="center",
                    va="bottom" if up else "top", fontsize=FS_SMALL, color=INK)
    ax.set_yscale("log"); ax.set_ylim(0.25, max(fp + tp) * 8)
    ax.set_xticks(x); ax.set_xticklabels([s for _, s in STAGES], fontsize=FS_SMALL)
    ax.set_xlim(-0.35, len(x) - 0.65)
    ax.yaxis.grid(True, color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_ylabel("Count (log scale)")
    ax.set_title(title, loc="left")


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0, c - h), min(1, c + h)


def loss_panel(ax, t):
    """where the truth variants ended up: reported, or lost at which step"""
    cats = [("Reported (final PASS)", BLUE), ("Failed support filter", GREYS[0]),
            ("Failed consensus (< 2 callers)", GREYS[1]), ("Failed FilterMutectCalls", GREYS[2]),
            ("Not called by Mutect2", GREYS[3])]
    counts = []
    for i, (vt, lab) in enumerate((("snps", "SNVs"), ("indels", "Indels"))):
        raw, pas, con, fin = (int(row(t, f"{cs}_main", vt).TP) for cs, _ in STAGES)
        truth = int(row(t, "final_pass_main", vt).truth)
        vals = [fin, con - fin, pas - con, raw - pas, truth - raw]
        if sum(vals) != truth or min(vals) < 0:
            die(f"{vt}: stage counts are not nested (check the benchmark tables): {vals}, truth {truth}")
        counts.append(vals)
        left = 0
        y = 1 - i
        for v, (name, col) in zip(vals, cats):
            w = 100 * v / truth
            ax.barh(y, w, left=left, height=0.58, color=col, edgecolor="white", lw=1.0)
            if w >= 4:
                ax.text(left + w / 2, y, f"{v:,}", ha="center", va="center", fontsize=FS_SMALL,
                        color="white" if col in (BLUE, GREYS[0]) else INK)
            left += w
    truths = [int(row(t, "final_pass_main", v).truth) for v in ("snps", "indels")]
    ax.set_yticks([1, 0]); ax.set_yticklabels([f"SNVs\n({truths[0]:,})", f"Indels\n({truths[1]:,})"])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 100); ax.set_ylim(-0.5, 1.5); ax.set_xlabel("Truth variants (%)")
    ax.spines["left"].set_visible(False)
    ax.legend(handles=[Patch(color=c, label=f"{n}: {a_:,} / {b_:,}") for (n, c), a_, b_ in zip(cats, *counts)],
              ncol=2, loc="upper left", bbox_to_anchor=(-0.02, -0.32), handlelength=1.0, columnspacing=1.0, fontsize=FS_SMALL,
              title="SNVs / indels", title_fontsize=6.2, alignment="left")
    ax.set_title("Fate of the truth variants", loc="left")


def vaf_panel(ax, d, vtype, title):
    """final-call recall by truth tumour VAF (INFO/TVAF of the SEQC2 truth records), 95% Wilson intervals"""
    tp, fn = (vaf_values(os.path.join(d, f), vtype) for f in ("tp-baseline.vcf.gz", "fn.vcf.gz"))
    if not tp and not fn:
        die(f"no INFO/TVAF on {vtype} records in {d}/tp-baseline.vcf.gz or fn.vcf.gz")
    edges = [0, 0.05, 0.10, 0.20, 0.40, 1.0001]; labs = ["< 5", "5–10", "10–20", "20–40", "≥ 40"]
    t_, f_ = np.histogram(tp, bins=edges)[0], np.histogram(fn, bins=edges)[0]
    n = t_ + f_
    x = np.arange(len(labs))
    for xi, k, m in zip(x, t_, n):
        if m == 0:
            ax.text(xi, 3, "no\nvariants", ha="center", va="bottom", fontsize=FS_SMALL, color=INK2)
            continue
        lo, hi = wilson(k, m); r = k / m
        ax.add_patch(plt.Rectangle((xi - 0.3, 0), 0.6, 100 * r, color=BLUE, alpha=0.18, lw=0))
        ax.vlines(xi, 100 * lo, 100 * hi, color=BLUE, lw=1.4, zorder=3)
        ax.plot(xi, 100 * r, "o", ms=5, color=BLUE, mec="white", mew=0.7, zorder=4)
        ax.text(xi, 100 * hi + 3, f"{100 * r:.0f}%\n{k}/{m}", ha="center", va="bottom", fontsize=FS_SMALL,
                color=INK2, linespacing=1.1)
    ax.set_xticks(x); ax.set_xticklabels(labs); ax.tick_params(axis="x", length=0); ax.set_xlim(-0.6, len(labs) - 0.4)
    ax.set_ylim(0, 125); ax.set_yticks([0, 25, 50, 75, 100]); ax.yaxis.grid(True, color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel("Truth tumour VAF (%)"); ax.set_ylabel("Recall (%)")
    ax.set_title(title, loc="left")
    print(f"{vtype} recall by VAF bin: " + ", ".join(f"{l}%: {k}/{m}" for l, k, m in zip(labs, t_, n)))


row_cache = {}


def somatic(a):
    t = read_metrics(a.somatic)
    fig = plt.figure(figsize=(W - 3 * MM, 175 * MM))    # panel letters sit outside the axes
    # explicit layout (figure fractions) so the gaps between panel rows are even
    L, R, Wd = 0.08, 0.58, 0.39
    ax = fig.add_axes([L, 0.735, Wd, 0.235]); pr_panel(ax, t, "snps", "SNVs"); letter(ax, "A")
    ax = fig.add_axes([R, 0.735, Wd, 0.235]); pr_panel(ax, t, "indels", "Indels"); letter(ax, "B")
    ax = fig.add_axes([L, 0.385, Wd, 0.17]); stage_panel(ax, t, "snps", "SNVs after each step"); letter(ax, "C")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.45))
    ax = fig.add_axes([R, 0.385, Wd, 0.17]); stage_panel(ax, t, "indels", "Indels after each step"); letter(ax, "D")
    ax = fig.add_axes([L, 0.115, Wd, 0.165]); loss_panel(ax, t); letter(ax, "E", x=-0.16, y=1.1)
    final_dir = os.path.join(os.path.dirname(os.path.abspath(a.somatic)), "vcfeval_final_pass_main")
    if not os.path.isfile(os.path.join(final_dir, "tp-baseline.vcf.gz")):
        die(f"{final_dir}/tp-baseline.vcf.gz not found: run README section 11.5 (score_somatic final_pass) first")
    ax = fig.add_axes([R, 0.115, Wd, 0.165]); vaf_panel(ax, final_dir, "snv", "Final SNV recall by allele fraction")
    letter(ax, "F", x=-0.2, y=1.1)
    save(fig, a.o or "Figure3")
    f = row(t, "final_pass_main", "snps"); g = row(t, "final_pass_main", "indels")
    print(f"final SNV recall {f.recall:.3f} precision {f.precision:.3f} | indel recall {g.recall:.3f} "
          f"precision {g.precision:.3f} (strict {row(t, 'final_pass_strict', 'indels').precision:.3f})")


# ======================================================================== germline + fusion
CLONE = re.compile(r"(^|[-,(])(RP\d+-|RP\d+\.|AC\d{6}|AL\d{6}|AP\d{6}|CT[ABCD]-|LINC\d|LOC\d|KB-)", re.I)


def miss_reason(text):
    first = re.split(r",\s+", str(text).strip())[0]
    if re.fullmatch(r"([A-Za-z0-9.]+)-\1", first):
        return "Within one gene"
    if "(" in first:
        return "Intergenic breakpoint"
    if CLONE.search(first):
        return "Non-coding partner"
    return "Two coding genes"


def germline_panel(ax, t):
    rows = []
    for vt, lab in (("snps", "SNV"), ("indels", "Indel")):
        b, f = row(t, "germline_before_filter", vt), row(t, "germline_after_filter", vt)
        rows += [(f"{lab} recall", b.recall, f.recall), (f"{lab} precision", b.precision, f.precision)]
    y = np.arange(len(rows))[::-1]
    for yy, (lab, vb, va) in zip(y, rows):
        ax.annotate("", xy=(va, yy), xytext=(vb, yy),
                    arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.0, mutation_scale=7,
                                    shrinkA=3.5, shrinkB=3.5))
        ax.plot(vb, yy, "o", ms=5.5, mfc="white", mec=INK, mew=1.0, zorder=3)
        ax.plot(va, yy, "o", ms=5.5, color=INK, zorder=4)
    lo = np.floor((min(min(r[1], r[2]) for r in rows) - 0.03) * 20) / 20
    ax.set_xlim(max(0, lo), 1.0); ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_yticks(y); ax.set_yticklabels([f"{r[0]}\n{r[1] + 1e-9:.3f} → {r[2] + 1e-9:.3f}" for r in rows], fontsize=6.3)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.xaxis.grid(True, color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel("Recall or precision")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec=INK, label="Before filter"),
                       Line2D([], [], marker="o", ls="", color=INK, label="After filter (PASS)")],
              loc="upper left", bbox_to_anchor=(0, -0.2), ncol=2, columnspacing=1.0, handletextpad=0.3)
    truth = int(row(t, "germline_after_filter", "snps").truth), int(row(t, "germline_after_filter", "indels").truth)
    ax.set_title(f"Germline, HG002\n({truth[0]:,} SNVs, {truth[1]:,} indels)", loc="left")


def fusion_events(path):
    if not os.path.isfile(path):
        die(f"file not found: {path}")
    r = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    need = {"SV_type", "truth_fusion", "status", "matched_call", "TIER"}
    if need - set(r.columns):
        die(f"{path} lacks columns {sorted(need - set(r.columns))}")
    found = r[r.status == "FOUND"].drop_duplicates("matched_call")    # two reference rows can share one call
    missed = r[r.status != "FOUND"].copy()
    missed["reason"] = missed.truth_fusion.map(miss_reason)
    return found, missed, len(r)


def fusion_matrix_panel(ax, found, missed, annotated):
    """one row per reference fusion: which callers found it, FusionInspector support, tier; misses with reason"""
    ann = {}
    if annotated:
        rows_ = [l.rstrip("\n").split("\t") for l in open(annotated) if l.strip() and not l.startswith("#")]
        hdr = rows_[0]; ix = {h: i for i, h in enumerate(hdr)}
        for f in rows_[1:]:
            g = lambda c: f[ix[c]] if c in ix and ix[c] < len(f) else ""
            key = "--".join(sorted(g("FusionName").upper().split("--")))
            ann[key] = dict(callers=set(g("Callers").split(",")) - {""}, fi=g("FI_Confirmed") == "yes")
    callers = [("arriba", "Arriba"), ("starfusion", "STAR-Fusion"), ("fusioncatcher", "FusionCatcher")]
    tiers = {"KNOWN_ONCOGENIC": "Known oncogenic", "LIKELY_ONCOGENIC": "Likely oncogenic", "KNOWN_LOW_SUPPORT": "Known, low support",
             "VUS": "VUS", "LOW_CONFIDENCE": "Low confidence", "LIKELY_ARTIFACT": "Likely artefact"}
    recs = []
    for r in found.itertuples():
        a_ = ann.get("--".join(sorted(str(r.matched_call).upper().split("--"))), {})
        recs.append((r.truth_fusion, r.SV_type, a_.get("callers", set()), a_.get("fi", False),
                     tiers.get(r.TIER, r.TIER or "."), True))
    recs.sort(key=lambda z: (-len(z[2]), z[0]))
    miss = sorted(((r.truth_fusion, r.SV_type, set(), False, r.reason, False) for r in missed.itertuples()),
                  key=lambda z: (z[4], z[0]))
    recs += miss
    n = len(recs)
    cx = {k: i for i, (k, _) in enumerate(callers)}
    xFI, xT, xS, xG = len(callers) + 0.2, len(callers) + 1.0, len(callers) + 5.8, len(callers) + 7.7
    for y, (name, svt, cs, fi, tier, ok) in enumerate(recs):
        if y % 2 == 0:
            ax.axhspan(y - 0.5, y + 0.5, color=BAND, lw=0, zorder=0)
        for k, i in cx.items():
            on = k in cs
            ax.plot(i, y, "o", ms=5.2 if on else 3.2, color=BLUE if on else GRID, mec="white" if on else GRID,
                    mew=0.6, zorder=3)
        if len(cs) > 1:
            xs = sorted(cx[k] for k in cs)
            ax.plot([xs[0], xs[-1]], [y, y], color=BLUE, lw=1.0, zorder=2)
        if ok:
            if fi:
                ax.plot(xFI, y, "D", ms=3.6, color=INK, zorder=3)
            else:
                ax.text(xFI, y, "–", ha="center", va="center", fontsize=FS_SMALL, color=INK2)
        ax.text(xT, y, tier, ha="left", va="center", fontsize=FS_SMALL, color=INK if ok else INK2,
                style="normal" if ok else "italic")
        ax.text(-0.7, y, f"{name}", ha="right", va="center", fontsize=FS_SMALL, color=INK if ok else INK2)
        ax.text(xS, y, svt, ha="left", va="center", fontsize=FS_SMALL, color=INK2)
    k_ok = sum(1 for z in recs if z[5])
    ax.axhline(k_ok - 0.5, color=INK2, lw=0.6)
    ax.text(xG, (k_ok - 1) / 2, f"Recovered\n{k_ok}", ha="center", va="center", fontsize=FS_SMALL, color=BLUE,
            rotation=90)
    if n > k_ok:
        ax.text(xG, (k_ok + n - 1) / 2, f"Missed\n{n - k_ok}", ha="center", va="center", fontsize=FS_SMALL,
                color=INK2, rotation=90)
    ax.set_xlim(-6.6, xG + 0.6); ax.set_ylim(n - 0.5, -1.4)
    for i, (_, lab) in enumerate(callers):
        ax.text(i, -1.0, lab, rotation=40, ha="left", va="bottom", fontsize=FS_SMALL)
    ax.text(xFI, -1.0, "FusionInspector", rotation=40, ha="left", va="bottom", fontsize=FS_SMALL)
    ax.text(xT, -1.0, "Tier / reason missed", ha="left", va="bottom", fontsize=FS_SMALL)
    ax.text(xS, -1.0, "SV type", ha="left", va="bottom", fontsize=FS_SMALL)
    ax.text(-0.7, -1.0, "Reference fusion", ha="right", va="bottom", fontsize=FS_SMALL)
    ax.axis("off")
    ax.set_title(f"Fusions, HCC1395: {k_ok} of {n} reference events recovered", loc="left", pad=34)
    ax.plot([], [], "D", ms=3.6, color=INK, label="FusionInspector confirmed")


def annotated_file(fusion_result):
    """<sample>_fusions_annotated.tsv of the RNA run: searched in the run folder above benchmark/"""
    import glob
    run = os.path.dirname(os.path.dirname(os.path.abspath(fusion_result)))
    hits = sorted(glob.glob(os.path.join(run, "**", "*_fusions_annotated.tsv"), recursive=True))
    if len(hits) != 1:
        die(f"expected one *_fusions_annotated.tsv under {run}, found {len(hits)}; keep fusion_truth_result.tsv in "
            "<RNA outdir>/benchmark/ (README section 13)")
    return hits[0]


def combined(a):
    t = read_metrics(a.germline)
    found, missed, nrows = fusion_events(a.fusion)
    n = len(found) + len(missed)
    H = max(80, 3.4 * n + 34)
    fig = plt.figure(figsize=(W - 3 * MM, H * MM))
    ax = fig.add_axes([0.15, 1 - 75 / H, 0.22, 63 / H]); germline_panel(ax, t); letter(ax, "A", x=-0.62)
    ax = fig.add_axes([0.45, 0.02, 0.54, 1 - 40 / H]); fusion_matrix_panel(ax, found, missed, annotated_file(a.fusion))
    ax.text(-0.02, 1 + 36 / (H * (1 - 40 / H)) * 0.0, "", transform=ax.transAxes)
    fig.text(0.40, 1 - 6 / H, "B", fontsize=9, fontweight="bold", va="top")
    save(fig, a.o or "Figure5")
    print(f"fusions: {len(found)} of {len(found) + len(missed)} distinct reference events recovered "
          f"({nrows} reference rows; {nrows - len(found) - len(missed)} share a call)")
    print("recovered by verdict:", found.Verdict.value_counts().to_dict())
    print("recovered by tier:", found.TIER.value_counts().to_dict())
    print("missed by reason:", missed.reason.value_counts().to_dict())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("somatic"); p.add_argument("--somatic", required=True); p.add_argument("-o")
    p = sp.add_parser("combined"); p.add_argument("--germline", required=True)
    p.add_argument("--fusion", required=True); p.add_argument("-o")
    a = ap.parse_args()
    {"somatic": somatic, "combined": combined}[a.cmd](a)


if __name__ == "__main__":
    main()