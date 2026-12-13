#!/usr/bin/env python
"""Figures of the mapping of all libraries to the masked reference.

Run by stage_01_genome/Snakefile, on the tables of scripts/mapping_library_stats.py and
scripts/mapping_depth_checks.py. Nothing here names a library, a sequence or a position.

  --libraries-figure   One panel per statistic, one point per library, the libraries in the order
                       of the branches. Colour: the runs a library was sequenced in.
  --depth-figure       Pooled read depth of all libraries along every chromosome of the masked
                       reference, with the masked stretches, the excluded stretches, the gaps, and
                       the runs of odd depth that were measured but are not excluded.
  --stays-figure       For every masked stretch, the relative depth of the copy that stays, in
                       every branch: all reads, and reads at mapping quality 30 or more.
  --branches-figure    For every branch, read depth along the chromosomes relative to the other
                       branches (windows of the branch comparison), as a heat map.
"""
import argparse
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ap = argparse.ArgumentParser()
ap.add_argument("--fai", required=True)
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--chromosome-pattern", required=True)
ap.add_argument("--n-bed", required=True, nargs="+")
ap.add_argument("--libraries-table", required=True)
ap.add_argument("--windows", required=True)
ap.add_argument("--masked", required=True)
ap.add_argument("--excluded", required=True)
ap.add_argument("--runs-table", required=True)
ap.add_argument("--masked-check", required=True)
ap.add_argument("--masked-check-branches", required=True)
ap.add_argument("--branch-windows", required=True)
ap.add_argument("--branch-low", required=True, type=float)
ap.add_argument("--branch-high", required=True, type=float)
for o in ("libraries-figure", "depth-figure", "stays-figure", "branches-figure"):
    ap.add_argument(f"--{o}", required=True)
a = ap.parse_args()

# colours: three slots that pass the colour-blindness check for every pair, and neutral greys
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})

fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
length = dict(zip(fai.seq, fai.length))
chrom_re = re.compile(a.chromosome_pattern)
chroms = {h: [s for s in length if s.startswith(h + "_") and chrom_re.search(s.split("_", 1)[1])] for h in a.haplotypes}


def short(seq):
    return seq.split("_", 1)[1] if "_" in seq else seq


def read_bed(path):
    try:
        return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["seq", "start", "end"], dtype={"seq": str}, comment="#")
    except pd.errors.EmptyDataError:
        return pd.DataFrame(dict(seq=pd.Series(dtype=str), start=pd.Series(dtype=int), end=pd.Series(dtype=int)))


n_runs = pd.concat([read_bed(p) for p in a.n_bed])
masked = pd.read_csv(a.masked, sep="\t", dtype={"seq": str}, keep_default_na=False)
excluded = pd.read_csv(a.excluded, sep="\t", dtype={"seq": str})
# a gap is a run of N that is not a masked stretch
is_mask = pd.Series(False, index=n_runs.index)
for r in masked.itertuples():
    is_mask |= ((n_runs.seq == r.seq) & (n_runs.start < r.end) & (n_runs.end > r.start)).to_numpy()
gaps = n_runs[~is_mask.to_numpy()]

# ============================================================ figure 1: one point per library
lt = pd.read_csv(a.libraries_table, sep="\t", keep_default_na=False, dtype={"library": str, "branch": str, "runs": str})
branches = list(dict.fromkeys(lt.branch))
pos, x, ticks = {}, 0.0, []
for b in branches:
    members = list(lt.library[lt.branch == b])
    for m in members:
        pos[m] = x
        x += 1
    ticks.append((x - (len(members) + 1) / 2, b))
    x += 0.8
xs = lt.library.map(pos).to_numpy()
run_sets = list(dict.fromkeys(lt.runs))
colour = {r: c for r, c in zip(run_sets, [BLUE, ORANGE, AQUA, MUTED])}
other_parts = [c[:-len("_relative_depth")] for c in lt.columns if c.endswith("_relative_depth")]
organelles = [p for p in other_parts if p not in ("una", "phix")]
panels = [("mapped_pct", "Mapped (% of reads)"), ("properly_paired_pct", "Properly paired (% of reads)"),
          ("unmapped_pct", "Unmapped (% of reads)"), ("mapq0_pct", "Mapping quality 0 (% of mapped reads)"),
          ("duplicate_pct", "Duplicates (% of examined reads)"), ("mismatch_pct", "Mismatches per 100 mapped bases"),
          ("insert_mean", "Insert size, mean (bp)"), ("single_copy_depth", "Single-copy depth (x)"),
          ("haplotype_ratio", f"Depth of {a.haplotypes[0]} over {a.haplotypes[-1]}")]
panels += [(f"{p}_relative_depth", f"{p}: depth relative to single-copy depth") for p in organelles]
panels += [(f"{p}_reads_pct", f"{p}: % of alignments") for p in ("phix",) if f"{p}_reads_pct" in lt]
ncol = 3
nrow = int(np.ceil(len(panels) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 2.1 * nrow + 0.9), sharex=True, squeeze=False)
for ax, (col, title) in zip(axes.flat, panels):
    v = pd.to_numeric(lt[col], errors="coerce").to_numpy()
    for r in run_sets:
        m = (lt.runs == r).to_numpy()
        ax.plot(xs[m], v[m], "o", ms=4.2, color=colour[r], mec="white", mew=0.5)
    ax.axhline(np.nanmedian(v), color=MUTED, lw=0.4, ls=(0, (4, 3)))
    ax.set_title(title, fontsize=9, color=INK, loc="left")
    ax.set_xticks([t for t, _ in ticks])
    ax.set_xticklabels([b for _, b in ticks])
    ax.tick_params(axis="x", length=0)
    ax.margins(x=0.02, y=0.15)
for ax in list(axes.flat)[len(panels):]:
    ax.axis("off")
for ax in axes[-1]:
    ax.set_xlabel("Branch (its libraries side by side)")
fig.legend(handles=[Line2D([], [], marker="o", ms=5, lw=0, color=colour[r], label=f"Runs {r.replace('+', ' and ')}") for r in run_sets]
           + [Line2D([], [], color=MUTED, lw=0.6, ls=(0, (4, 3)), label="Median of the libraries")],
           loc="upper center", ncol=len(run_sets) + 1, fontsize=8.5, bbox_to_anchor=(0.5, 1 - 0.32 / (2.1 * nrow + 0.9)))
fig.suptitle(f"The {len(lt)} libraries mapped to the masked reference", fontsize=11, y=1.0, color=INK)
fig.subplots_adjust(hspace=0.42, wspace=0.22, top=1 - 0.95 / (2.1 * nrow + 0.9))
fig.savefig(a.libraries_figure)
plt.close(fig)

# ====================================================== figure 2: depth along every chromosome
dep = pd.read_csv(a.windows, sep="\t", dtype={"seq": str})
by_seq = {k: g.reset_index(drop=True) for k, g in dep.groupby("seq", sort=False)}
runs = pd.read_csv(a.runs_table, sep="\t", dtype={"seq": str})
new_runs = runs[runs.excluded_pct < 50]
names = list(dict.fromkeys(short(s) for h in a.haplotypes for s in chroms[h]))
nrow, ncol = max(1, len(names)), max(1, len(a.haplotypes))
fig, axes = plt.subplots(nrow, ncol, figsize=(5.5 * ncol, 0.95 * nrow + 1.6), sharex=True, sharey=True, squeeze=False)
xmax = max([length[s] for h in a.haplotypes for s in chroms[h]] or [1]) / 1e6
marks = (("gap", GREY, 0.55, gaps), ("excluded", ORANGE, 0.35, excluded), ("masked", BLUE, 0.45, masked), ("new", AQUA, 0.45, new_runs))
for col, h in enumerate(a.haplotypes):
    for row, name in enumerate(names):
        ax = axes[row, col]
        seq = next((s for s in chroms[h] if short(s) == name), None)
        if seq is None:
            ax.axis("off")
            continue
        g = by_seq[seq]
        x = (g.start + g.end) / 2e6
        for kind, c, alpha, table in marks:
            for r in table[table.seq == seq].itertuples():
                ax.axvspan(r.start / 1e6, r.end / 1e6, color=c, alpha=alpha, lw=0)
                if kind != "gap":
                    ax.plot([(r.start + r.end) / 2e6], [3.18], marker="v", ms=3.2, color=c, clip_on=False, lw=0)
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
fig.supylabel(f"Read depth of all {len(lt)} libraries together, relative to single-copy depth", fontsize=9, x=0.07)
fig.legend(handles=[Line2D([], [], color=INK, lw=0.9, label="Median of 11 windows (grey points: single windows)"),
                    Patch(facecolor=BLUE, alpha=0.55, label="Masked: N in the mapping reference"),
                    Patch(facecolor=ORANGE, alpha=0.45, label="Excluded: stays in the reference, not used for calling"),
                    Patch(facecolor=AQUA, alpha=0.55, label="Run of odd depth, measured here, less than half excluded"),
                    Patch(facecolor=GREY, alpha=0.7, label="Gap")],
           loc="upper center", ncol=2, fontsize=8.5, bbox_to_anchor=(0.5, 1 - 0.30 / (0.95 * nrow + 1.6)))
fig.suptitle("Read depth along the chromosomes, measured on the masked reference", fontsize=11, y=1.0, color=INK)
fig.text(0.5, 0.25 / (0.95 * nrow + 1.6), "Triangles mark every masked, excluded or newly found stretch, also those too short to see. "
         "Depth above 3 is drawn at 3. Unplaced contigs are not drawn.", ha="center", fontsize=7.5, color=MUTED)
fig.subplots_adjust(hspace=0.32, wspace=0.04, top=1 - 1.3 / (0.95 * nrow + 1.6), bottom=0.85 / (0.95 * nrow + 1.6))
fig.savefig(a.depth_figure)
plt.close(fig)

# ======================================================== figure 3: the stretches that stay
mc = pd.read_csv(a.masked_check_branches, sep="\t", keep_default_na=False, dtype={"branch": str})
ids = list(dict.fromkeys(mc["mask"]))
fig, ax = plt.subplots(figsize=(max(6.5, 0.55 * len(ids) + 2.2), 3.9))
for i, m in enumerate(ids):
    g = mc[mc["mask"] == m]
    ax.plot(np.full(len(g), i - 0.14), g.relative_depth, "o", ms=3.8, color=BLUE, mec="white", mew=0.4, alpha=0.9)
    ax.plot(np.full(len(g), i + 0.14), g.relative_depth_mapq30, "o", ms=3.8, color=ORANGE, mec="white", mew=0.4, alpha=0.9)
pooled = pd.read_csv(a.masked_check, sep="\t", keep_default_na=False).set_index("mask")
has_before = "before_relative_depth" in pooled and pd.to_numeric(pooled.before_relative_depth, errors="coerce").notna().any()
if has_before:
    for i, m in enumerate(ids):
        ax.plot([i - 0.14], [float(pooled.loc[m, "before_relative_depth"])], "D", ms=4.2, mfc="white", mec=BLUE, mew=1.0)
        ax.plot([i + 0.14], [float(pooled.loc[m, "before_relative_depth_mapq30"])], "D", ms=4.2, mfc="white", mec=ORANGE, mew=1.0)
ax.axhline(1, color=MUTED, lw=0.4, ls=(0, (4, 3)))
ax.set_xticks(range(len(ids)))
ax.set_xticklabels(ids, rotation=0)
ax.set_ylim(0, max(2.05, float(mc.relative_depth.max()) + 0.1) if len(mc) else 2.05)
ax.set_ylabel("Depth of the copy that stays,\nrelative to single-copy depth")
ax.set_xlabel("Masked stretch (one point per branch)")
handles = [Line2D([], [], marker="o", ms=5, lw=0, color=BLUE, label="All reads"),
           Line2D([], [], marker="o", ms=5, lw=0, color=ORANGE, label="Reads at mapping quality 30 or more")]
if has_before:
    handles.append(Line2D([], [], marker="D", ms=4.5, lw=0, mfc="white", mec=MUTED, mew=1.0, label="Open diamonds: before masking (probe libraries, unmasked reference)"))
ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=8.5)
ax.set_title("After masking: the copy that stays carries the reads of both", fontsize=11, color=INK, loc="left", pad=26)
fig.savefig(a.stays_figure)
plt.close(fig)

# ====================================================== figure 4: each branch against the others
bw = pd.read_csv(a.branch_windows, sep="\t", dtype={"seq": str})
bcols = [c for c in bw.columns if c not in ("seq", "start", "end", "acgt_share", "median_relative_depth")]
cmap = LinearSegmentedColormap.from_list("two_hues", [BLUE, "#f2f2f2", ORANGE])
cmap.set_bad("white")
lo, hi = min(0.5, a.branch_low), max(1.5, a.branch_high)
norm = TwoSlopeNorm(vmin=lo, vcenter=1, vmax=hi)
fig, axes = plt.subplots(len(a.haplotypes), 1, figsize=(13, (0.2 * len(bcols) + 0.95) * len(a.haplotypes) + 1.0), squeeze=False,
                         gridspec_kw=dict(hspace=0.75 / (0.2 * len(bcols) + 0.2)))
for ax, h in zip(axes[:, 0], a.haplotypes):
    blocks, edges, mids, at = [], [], [], 0
    for s in chroms[h]:
        g = bw[bw.seq == s]
        blocks.append(g[bcols].to_numpy(float).T)
        blocks.append(np.full((len(bcols), 2), np.nan))          # a white gap between chromosomes
        mids.append((at + len(g) / 2, short(s).split("_")[0]))
        at += len(g) + 2
    img = np.hstack(blocks) if blocks else np.zeros((len(bcols), 1))
    im = ax.imshow(img, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_yticks(range(len(bcols)))
    ax.set_yticklabels(bcols, fontsize=7)
    ax.set_xticks([m for m, _ in mids])
    ax.set_xticklabels([n for _, n in mids], fontsize=7.5)
    ax.tick_params(length=0)
    ax.set_title(f"Haplotype {h}", fontsize=10, color=INK, loc="left")
    for sp in ax.spines.values():
        sp.set_visible(False)
height = fig.get_size_inches()[1]
fig.subplots_adjust(left=0.035, right=0.925, top=1 - 0.8 / height, bottom=0.35 / height)
cb = fig.colorbar(im, cax=fig.add_axes([0.94, 0.3, 0.009, 0.4]))          # its own axes: it must not take room from the panels
cb.set_label("Depth of the branch relative to the median of the branches", fontsize=8.5)
cb.outline.set_visible(False)
fig.suptitle("Each branch against the others: read depth along the chromosomes", fontsize=11, color=INK, x=0.48, y=1 - 0.12 / height)
fig.savefig(a.branches_figure)
plt.close(fig)
