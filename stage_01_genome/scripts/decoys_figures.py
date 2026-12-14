#!/usr/bin/env python
"""Figure of the mapping with decoys: what the decoys changed in every library.

Run by stage_01_genome/Snakefile (rule decoys_figures), on the table of scripts/round_compare.py
and the contig table of scripts/unmapped_contigs.py. Nothing here names a library, a sequence or
a position.

  --libraries-figure   Three panels, the libraries in the order of the branches:
                       1. reads that did not map, % of reads, without and with the decoys
                       2. reads on a decoy, % of reads, by where they were without the decoys
                       3. bases of the decoys of which the library holds more reads than any other
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ap = argparse.ArgumentParser()
ap.add_argument("--libraries-table", required=True, help="one row per library (round_compare.py)")
ap.add_argument("--contigs", required=True, help="contig table of the assembly that gives the decoys")
ap.add_argument("--label-before", required=True)
ap.add_argument("--label-after", required=True)
ap.add_argument("--libraries-figure", required=True)
a = ap.parse_args()

# colours: three slots that pass the colour-blindness check for every pair, and neutral greys
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})

lt = pd.read_csv(a.libraries_table, sep="\t", keep_default_na=False, dtype={"library": str, "branch": str})   # "NA" is a library name
contigs = pd.read_csv(a.contigs, sep="\t", keep_default_na=False, usecols=["length_bp", "top_library", "decoy"],
                      dtype={"top_library": str, "decoy": str})
top_bp = contigs[contigs.decoy == "yes"].groupby("top_library").length_bp.sum()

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
reads = lt.reads_after.to_numpy(dtype=float)

fig, axes = plt.subplots(3, 1, figsize=(11.5, 8.6), sharex=True)

# 1. reads that did not map, before and after
ax = axes[0]
before, after = lt.unmapped_before_pct.to_numpy(dtype=float), lt.unmapped_after_pct.to_numpy(dtype=float)
ax.vlines(xs, after, before, color=GREY, lw=1.0, zorder=1)
ax.plot(xs, before, "o", ms=5, mfc="white", mec=MUTED, mew=1.0, zorder=2)
ax.plot(xs, after, "o", ms=5, color=BLUE, mec="white", mew=0.5, zorder=3)
ax.set_yscale("log")
ax.set_yticks([0.25, 0.5, 1, 2, 4])
ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"])
ax.minorticks_off()
ax.set_ylabel("% of reads (log scale)")
ax.set_title("Reads that did not map", fontsize=9, color=INK, loc="left")
ax.legend(handles=[Line2D([], [], marker="o", ms=5.5, lw=0, mfc="white", mec=MUTED, mew=1.0, label=f"Without the decoys ({a.label_before})"),
                   Line2D([], [], marker="o", ms=5.5, lw=0, color=BLUE, label=f"With the decoys ({a.label_after})")],
          loc="upper right", fontsize=8.5, ncol=2, bbox_to_anchor=(1.0, 1.16))
worst = int(np.argmax(before))
ax.annotate(lt.library[worst], (xs[worst], before[worst]), xytext=(6, 0), textcoords="offset points", fontsize=8, color=INK, va="center")

# 2. reads on a decoy, by where they were before
ax = axes[1]
parts = [("was_neither", "Did not map, nor did its mate", BLUE), ("was_one_unmapped", "Did not map, its mate did", AQUA),
         ("was_mapped", "Mapped to the reference", ORANGE)]
bottom = np.zeros(len(lt))
for col, label, colour in parts:
    v = 100 * lt[col].to_numpy(dtype=float) / reads
    ax.bar(xs, v, bottom=bottom, width=0.78, color=colour, edgecolor="white", linewidth=0.6, label=label)
    bottom += v
ax.set_ylabel("% of reads")
ax.set_title("Reads on a decoy", fontsize=9, color=INK, loc="left")
ax.legend(handles=[Patch(color=c, label=label) for _, label, c in parts], loc="upper left", fontsize=8.5, ncol=1,
          title="Without the decoys, the read", title_fontsize=8.5, alignment="left")
mapped = 100 * lt.was_mapped.to_numpy(dtype=float) / reads
most = int(np.argmax(mapped))
ax.annotate(f"{lt.library[most]}: {mapped[most]:.2f}% were mapped", (xs[most], bottom[most]), xytext=(0, 6), textcoords="offset points",
            fontsize=8, color=INK, ha="center")

# 3. where the decoys come from
ax = axes[2]
v = lt.library.map(top_bp).fillna(0).to_numpy(dtype=float) / 1e6
ax.bar(xs, v, width=0.78, color=BLUE, edgecolor="white", linewidth=0.6)
ax.set_ylabel("Mbp of decoys")
ax.set_title("Decoys of which the library holds more reads than any other library", fontsize=9, color=INK, loc="left")
for i in np.argsort(v)[::-1][:2]:
    ax.annotate(f"{lt.library[i]} {v[i]:.1f}", (xs[i], v[i]), xytext=(0, 3), textcoords="offset points", fontsize=8, color=INK, ha="center")
ax.set_xticks([t for t, _ in ticks])
ax.set_xticklabels([b for _, b in ticks])
ax.set_xlabel("Branch (its libraries side by side)")
for ax in axes:
    ax.tick_params(axis="x", length=0)
    ax.margins(x=0.012)
    ax.grid(axis="y", color=LIGHT, lw=0.5)
    ax.set_axisbelow(True)
axes[1].margins(y=0.18)
axes[2].margins(y=0.14)
fig.suptitle(f"What the decoys changed: {len(lt)} libraries mapped without and with them", fontsize=11, y=0.97, color=INK)
fig.subplots_adjust(hspace=0.36, top=0.89)
fig.savefig(a.libraries_figure)
plt.close(fig)
