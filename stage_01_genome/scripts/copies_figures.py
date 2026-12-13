#!/usr/bin/env python
"""Figures of the `copies` target: where the reference and the tree disagree on how often a
stretch occurs, and what was done about it.

Run by stage_01_genome/Snakefile (rule copies_figures), on the tables of scripts/decide_masks.py.
Nothing here names a sequence or a position: the panels follow from the tables.

  --depth-figure   Read depth of the probe along every chromosome, one column per haplotype, with
                   the masked stretches, the excluded stretches and the gaps marked.
  --tests-figure   The two depth tests: copies in the tree for the duplicate contigs that stage 1
                   left out, and for the near-identical pairs.
  --closeups       One close-up for every group of masked stretches with --closeup-min-bp or more
                   masked bases (masked stretches of one sequence within --closeup-join-bp of each
                   other form a group): the alignments between that part of the sequence and the
                   sequence that holds most of the copies that stay, with read depth along both.
                   The file given here lists the close-ups that were written, one per line:
                   file name, masked sequence, start, end, masked bases, other sequence, start, end.
                   The pictures are written next to it as copies_closeup_<n>.png.
"""
import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from copies_lib import read_bed, read_fai, read_paf

ap = argparse.ArgumentParser()
ap.add_argument("--fai", required=True)
ap.add_argument("--chromosome-pattern", required=True)
ap.add_argument("--gaps", required=True)
ap.add_argument("--windows", required=True)
ap.add_argument("--masked", required=True)
ap.add_argument("--excluded", required=True)
ap.add_argument("--pairs", required=True)
ap.add_argument("--duplicates", required=True)
ap.add_argument("--paf", required=True, nargs="+")
ap.add_argument("--probe", required=True, nargs="+")
ap.add_argument("--one-copy-below", required=True, type=float)
ap.add_argument("--two-copies-from", required=True, type=float)
ap.add_argument("--pair-max-divergence", required=True, type=float)
ap.add_argument("--closeup-min-bp", required=True, type=int)
ap.add_argument("--closeup-join-bp", required=True, type=int)
ap.add_argument("--depth-figure", required=True)
ap.add_argument("--tests-figure", required=True)
ap.add_argument("--closeups", required=True)
a = ap.parse_args()

# colours: three slots that pass the colour-blindness check for every pair, and neutral greys
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})

length = read_fai(a.fai)
chrom_re = re.compile(a.chromosome_pattern)
haps = list(dict.fromkeys(s.split("_", 1)[0] for s in length))
chroms = {h: [s for s in length if s.startswith(h + "_") and chrom_re.search(s.split("_", 1)[1])] for h in haps}
gaps = read_bed(a.gaps)
dep = pd.read_csv(a.windows, sep="\t", dtype={"seq": str})
by_seq = {k: g.reset_index(drop=True) for k, g in dep.groupby("seq", sort=False)}
masked = pd.read_csv(a.masked, sep="\t", dtype={"seq": str})
excluded = pd.read_csv(a.excluded, sep="\t", dtype={"seq": str})
near = pd.read_csv(a.pairs, sep="\t")
dd = pd.read_csv(a.duplicates, sep="\t")
probe = ", ".join(a.probe)


def short(seq):
    return seq.split("_", 1)[1] if "_" in seq else seq


# ====================================================== figure 1: depth along every chromosome
names = list(dict.fromkeys(short(s) for h in haps for s in chroms[h]))        # one row per chromosome name
nrow, ncol = max(1, len(names)), max(1, len(haps))
fig, axes = plt.subplots(nrow, ncol, figsize=(5.5 * ncol, 0.95 * nrow + 1.6), sharex=True, sharey=True, squeeze=False)
xmax = max([length[s] for h in haps for s in chroms[h]] or [1]) / 1e6
marks = (("gap", GREY, 0.55, gaps), ("excluded", ORANGE, 0.35, excluded), ("masked", BLUE, 0.45, masked))
for col, h in enumerate(haps):
    for row, name in enumerate(names):
        ax = axes[row, col]
        seq = next((s for s in chroms[h] if short(s) == name), None)
        if seq is None:
            ax.axis("off")
            continue
        g = by_seq[seq]
        x = (g.start + g.end) / 2e6
        for kind, colour, alpha, table in marks:
            for r in table[table.seq == seq].itertuples():
                ax.axvspan(r.start / 1e6, r.end / 1e6, color=colour, alpha=alpha, lw=0)
                if kind != "gap":
                    ax.plot([(r.start + r.end) / 2e6], [3.18], marker="v", ms=3.2, color=colour, clip_on=False, lw=0)
        ax.plot(x, g.relative_depth.clip(upper=3), ",", color=GREY, alpha=0.6, rasterized=True)
        ax.plot(x, g.relative_depth.rolling(11, center=True, min_periods=1).median().clip(upper=3), color=INK, lw=0.7)
        ax.axhline(1, color=MUTED, lw=0.4, ls=(0, (4, 3)))
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 3)
        ax.set_yticks([0, 1, 2, 3])
        ax.text(0.012, 0.90, name, transform=ax.transAxes, ha="left", va="top", fontsize=8, color=INK)
        if row == 0:
            ax.set_title(f"Haplotype {h}", fontsize=10, color=INK, pad=14)
        if row == nrow - 1:
            ax.set_xlabel("Position (Mbp)")
fig.supylabel(f"Read depth of the probe ({probe}), relative to single-copy depth", fontsize=9, x=0.07)
fig.legend(handles=[Line2D([], [], color=INK, lw=0.9, label="Median of 11 windows (grey points: single windows)"),
                    Patch(facecolor=BLUE, alpha=0.55, label="Masked: replaced by N in the mapping reference"),
                    Patch(facecolor=ORANGE, alpha=0.45, label="Excluded: stays in the reference, not used for calling"),
                    Patch(facecolor=GREY, alpha=0.7, label="Gap")],
           loc="upper center", ncol=2, fontsize=8.5, bbox_to_anchor=(0.5, 1 - 0.35 / (0.95 * nrow + 1.6)))
fig.suptitle("Read depth along the chromosomes, measured on the unmasked reference", fontsize=11, y=1.0, color=INK)
fig.text(0.5, 0.25 / (0.95 * nrow + 1.6), "Triangles mark every masked or excluded stretch, also those too short to see. "
         "Depth above 3 is drawn at 3. Unplaced contigs are not drawn.", ha="center", fontsize=7.5, color=MUTED)
fig.subplots_adjust(hspace=0.32, wspace=0.04, top=1 - 1.15 / (0.95 * nrow + 1.6), bottom=0.85 / (0.95 * nrow + 1.6))
fig.savefig(a.depth_figure)
plt.close(fig)

# ================================================================ figure 2: the two depth tests
fig, (p1, p2) = plt.subplots(1, 2, figsize=(12.5, 4.6), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.34))
t = dd[dd.copies_in_tree.notna()]
top = max(2.3, float(t.copies_in_tree.max()) + 0.1) if len(t) else 2.3
bins = np.arange(0.5, top + 0.05, 0.05)
for v, c in (("one copy", BLUE), ("unclear", GREY), ("two copies", ORANGE)):
    p1.hist(t[t.verdict == v].copies_in_tree, bins=bins, color=c, edgecolor="white", linewidth=0.6,
            label=f"{v[0].upper() + v[1:]}: {(t.verdict == v).sum()}")
for v in (a.one_copy_below, a.two_copies_from):
    p1.axvline(v, color=MUTED, lw=0.5, ls=(0, (4, 3)))
p1.set_xlabel("Copies in the tree\ndepth of the stretch that the contig repeats / single-copy depth")
p1.set_ylabel("Duplicate contigs")
p1.set_title(f"The {len(t)} duplicate contigs left out of the reference", fontsize=10, color=INK, loc="left", pad=24)
p1.legend(fontsize=8, loc="lower left", bbox_to_anchor=(-0.02, 0.995), ncol=3, columnspacing=1.2, handletextpad=0.4)

kinds = list(dict.fromkeys(["between haplotypes"] + [f"within {h}" for h in haps]))
ypos = {k: len(kinds) - 1 - i for i, k in enumerate(kinds)}


def group(decision):
    if "masked" in decision and not decision.startswith("not masked"):
        return "One stretch masked"
    if "two copies" in decision:
        return "Both excluded: the tree has both"
    return "Both excluded: another reason"


colour = {"One stretch masked": BLUE, "Both excluded: the tree has both": ORANGE, "Both excluded: another reason": GREY}
rng = np.random.default_rng(1)
xhi = 3.2
for r in near.itertuples():
    y = ypos[r.kind] + rng.uniform(-0.22, 0.22)
    p2.scatter(min(r.copies_in_tree, xhi), y, s=18 + 60 * np.sqrt(r.length_bp / 1e6), color=colour[group(r.decision)],
               edgecolor="white", linewidth=1.0, zorder=3)
for v in (a.one_copy_below, a.two_copies_from):
    p2.axvline(v, color=MUTED, lw=0.5, ls=(0, (4, 3)))
p2.set_yticks(list(ypos.values()), [k.replace("within ", "within\n").replace("between ", "between\n") for k in ypos])
p2.set_ylim(-0.6, len(kinds) - 0.4)
p2.set_xlim(0.6, xhi + 0.1)
p2.set_xlabel("Copies in the tree\n2 × depth over both stretches together / single-copy depth")
p2.set_title(f"The {len(near)} near-identical pairs", fontsize=10, color=INK, loc="left", pad=24)
p2.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=k, ms=6) for k, c in colour.items()],
          fontsize=8, loc="lower left", bbox_to_anchor=(-0.02, 0.995), ncol=3, columnspacing=1.0, handletextpad=0.3)
p2.grid(axis="x", color=LIGHT, lw=0.5, zorder=0)
p2.text(1.0, -0.19, f"Point area grows with the length of the pair. Values above {xhi} are drawn at {xhi}.", transform=p2.transAxes,
        ha="right", fontsize=7.5, color=MUTED)
fig.suptitle(f"Read depth of the probe ({probe}) tells a sequence that was assembled twice from two real copies", fontsize=11, y=1.06, color=INK)
fig.savefig(a.tests_figure)
plt.close(fig)

# =================================================================== close-ups of masked groups
groups = []
for seq, g in masked.sort_values(["seq", "start"]).groupby("seq", sort=False):
    cur = None
    for r in g.itertuples():
        if cur is not None and r.start - cur["end"] <= a.closeup_join_bp:
            cur["end"] = max(cur["end"], r.end)
            cur["rows"].append(r)
        else:
            cur = dict(seq=seq, start=r.start, end=r.end, rows=[r])
            groups.append(cur)
groups = [g for g in groups if sum(r.length_bp for r in g["rows"]) >= a.closeup_min_bp]
groups.sort(key=lambda g: (list(length).index(g["seq"]), g["start"]))

paf = {}
if groups:
    for path in a.paf:
        q, t = os.path.basename(path)[:-len(".paf")].split("_vs_")
        paf[(q, t)] = read_paf(path, keep=lambda row: row[3] - row[2] >= 5000)


def segments(ax, xseq, xr, yseq, yr):
    """The alignments between a stretch of one sequence (x) and a stretch of another (y)."""
    hx, hy = xseq.split("_", 1)[0], yseq.split("_", 1)[0]
    parts = []
    for (q, t), d in paf.items():
        if (q, t) == (hy, hx):
            parts.append(d[(d.q == yseq) & (d.t == xseq)].rename(columns={"ts": "x0", "te": "x1", "qs": "y0", "qe": "y1"}))
        if (q, t) == (hx, hy):
            parts.append(d[(d.q == xseq) & (d.t == yseq)].rename(columns={"qs": "x0", "qe": "x1", "ts": "y0", "te": "y1"}))
    al = pd.concat(parts) if parts else pd.DataFrame(columns=["x0", "x1", "y0", "y1", "strand", "de"])
    al = al[(al.x1 > xr[0]) & (al.x0 < xr[1]) & (al.y1 > yr[0]) & (al.y0 < yr[1])]
    for is_near, colour_, lw, z in ((False, GREY, 0.9, 2), (True, BLUE, 2.2, 3)):
        b = al[(al.de * 100 <= a.pair_max_divergence) == is_near]
        segs = [((r.x0 / 1e6, (r.y0 if r.strand == "+" else r.y1) / 1e6), (r.x1 / 1e6, (r.y1 if r.strand == "+" else r.y0) / 1e6))
                for r in b.itertuples()]
        ax.add_collection(LineCollection(segs, colors=colour_, linewidths=lw, zorder=z, capstyle="butt"))


def depth_panel(ax, seq, lo, hi, horizontal):
    g = by_seq[seq]
    g = g[(g.end > lo) & (g.start < hi)]
    pos, rel = (g.start + g.end) / 2e6, g.relative_depth.clip(upper=2)
    if horizontal:
        ax.plot(pos, rel, color=INK, lw=0.7)
        for v in (0.5, 1):
            ax.axhline(v, color=MUTED, lw=0.4, ls=(0, (4, 3)))
        ax.set_ylim(0, 1.6)
        ax.set_yticks([0, 0.5, 1])
    else:
        ax.plot(rel, pos, color=INK, lw=0.7)
        for v in (0.5, 1):
            ax.axvline(v, color=MUTED, lw=0.4, ls=(0, (4, 3)))
        ax.set_xlim(0, 1.6)
        ax.set_xticks([0, 0.5, 1])


lines = []
outdir = os.path.dirname(a.closeups)
for old in os.listdir(outdir):
    if re.fullmatch(r"copies_closeup_\d+\.png", old):
        os.remove(os.path.join(outdir, old))
for n, g in enumerate(groups, 1):
    yseq = g["seq"]
    others = {}
    for r in g["rows"]:
        oseq, span = r.other_copy.rsplit(":", 1)
        s, e = (int(v) for v in span.split("-"))
        others.setdefault(oseq, []).append((s, e))
    xseq = max(others, key=lambda k: sum(e - s for s, e in others[k]))
    x0, x1 = min(s for s, e in others[xseq]), max(e for s, e in others[xseq])
    pad_y, pad_x = 0.15 * (g["end"] - g["start"]), 0.15 * (x1 - x0)
    yr = (max(0, g["start"] - pad_y), min(length[yseq], g["end"] + pad_y))
    xr = (max(0, x0 - pad_x), min(length[xseq], x1 + pad_x))
    fig = plt.figure(figsize=(10.5, 7.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[5, 1], height_ratios=[1, 0.2], hspace=0.07, wspace=0.05)
    a1 = fig.add_subplot(gs[0, 0])
    a3 = fig.add_subplot(gs[1, 0], sharex=a1)
    s1 = fig.add_subplot(gs[0, 1], sharey=a1)
    segments(a1, xseq, xr, yseq, yr)
    thin = 0.004 * (yr[1] - yr[0])                       # a short gap is drawn this thick, to be seen
    for r in gaps[gaps.seq == yseq].itertuples():
        if r.end > yr[0] and r.start < yr[1]:
            for ax in (a1, s1):
                ax.axhspan(r.start / 1e6, max(r.end, r.start + thin) / 1e6, color=GREY, alpha=0.55, lw=0, zorder=1)
    for r in masked[masked.seq == yseq].itertuples():
        if r.end > yr[0] and r.start < yr[1]:
            s1.axhspan(r.start / 1e6, r.end / 1e6, color=BLUE, alpha=0.18, lw=0, zorder=0)
    for r in masked[masked.seq == xseq].itertuples():
        if r.end > xr[0] and r.start < xr[1]:
            a3.axvspan(r.start / 1e6, r.end / 1e6, color=BLUE, alpha=0.18, lw=0, zorder=0)
    depth_panel(s1, yseq, *yr, horizontal=False)
    depth_panel(a3, xseq, *xr, horizontal=True)
    a1.set_xlim(xr[0] / 1e6, xr[1] / 1e6)
    a1.set_ylim(yr[0] / 1e6, yr[1] / 1e6)
    a1.set_ylabel(f"{yseq} (Mbp)")
    a3.set_ylabel("Depth")
    a3.set_xlabel(f"{xseq} (Mbp)")
    s1.set_xlabel("Depth")
    plt.setp(a1.get_xticklabels(), visible=False)
    plt.setp(s1.get_yticklabels(), visible=False)
    a1.grid(color=LIGHT, lw=0.5, zorder=0)
    bp = sum(r.length_bp for r in g["rows"])
    fig.legend(handles=[Line2D([], [], color=BLUE, lw=2.2, label=f"Alignment differing at {a.pair_max_divergence}% of positions or less"),
                        Line2D([], [], color=GREY, lw=1.0, label=f"Alignment differing at more than {a.pair_max_divergence}%"),
                        Patch(facecolor=GREY, alpha=0.6, label=f"Gap in {yseq}"),
                        Patch(facecolor=BLUE, alpha=0.25, label="Masked (in the depth panels)"),
                        Line2D([], [], color=INK, lw=0.8, label="Read depth of the probe on the unmasked reference, relative to single-copy depth (dashes at 0.5 and 1)")],
               loc="upper center", ncol=2, fontsize=8.5, bbox_to_anchor=(0.5, 0.965))
    fig.suptitle(f"{yseq}, {g['start'] / 1e6:.2f} to {g['end'] / 1e6:.2f} Mbp: {bp:,} bp masked in {len(g['rows'])} stretches "
                 f"({', '.join(r.mask for r in g['rows'])})", fontsize=11, y=0.995, color=INK)
    name = f"copies_closeup_{n}.png"
    fig.savefig(os.path.join(outdir, name))
    plt.close(fig)
    lines.append("\t".join(str(v) for v in (name, yseq, g["start"], g["end"], bp, xseq, x0, x1)))
with open(a.closeups, "w") as fh:
    fh.write("file\tmasked_sequence\tstart\tend\tmasked_bp\tother_sequence\tother_start\tother_end\n")
    fh.write("".join(line + "\n" for line in lines))
print(f"figures written: {a.depth_figure}, {a.tests_figure}, {len(lines)} close-ups")
