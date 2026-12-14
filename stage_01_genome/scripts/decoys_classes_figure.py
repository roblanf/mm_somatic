#!/usr/bin/env python
"""Figure of the named decoys: which kinds of organism are in which library.

Run by stage_01_genome/Snakefile (rule unm_names_figure), on the table per library of
scripts/unmapped_contig_names.py. Nothing here names a library or a class.

  --figure   One panel per class of decoy that holds at least --min-share % of the reads on the
             decoys, the class with most reads first. In every panel one mark per library, in the
             order of the branches: its reads on the decoys of that class, per million of its
             reads. All panels have the same log scale. A library without such reads is drawn on
             the bottom line as an open mark.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--by-library", required=True, help="one row per library (unmapped_contig_names.py)")
ap.add_argument("--min-share", type=float, required=True, help="share of the reads on decoys, in percent, that a class needs for a panel")
ap.add_argument("--figure", required=True)
a = ap.parse_args()

BLUE = "#257de0"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})

t = pd.read_csv(a.by_library, sep="\t", keep_default_na=False, dtype={"library": str, "branch": str})   # "NA" is a library name
classes = [c[:-len("_per_million")] for c in t.columns if c.endswith("_per_million")]
share = {c: 100 * t[c].sum() / max(1, t.on_decoys.sum()) for c in classes}
shown = [c for c in sorted(classes, key=lambda c: -share[c]) if share[c] >= a.min_share]

branches = list(dict.fromkeys(t.branch))
pos, x, ticks = {}, 0.0, []
for b in branches:
    members = list(t.library[t.branch == b])
    for m in members:
        pos[m] = x
        x += 1
    ticks.append((x - (len(members) + 1) / 2, b))
    x += 0.8
xs = t.library.map(pos).to_numpy()

values = {c: 1e6 * t[c].to_numpy(dtype=float) / t.reads.to_numpy(dtype=float) for c in shown}
positive = np.concatenate([v[v > 0] for v in values.values()])
low, high = 10 ** np.floor(np.log10(positive.min() / 2)), 10 ** np.ceil(np.log10(positive.max()))

fig, axes = plt.subplots(len(shown), 1, figsize=(11.5, 1.75 * len(shown) + 1.2), sharex=True, sharey=True, squeeze=False)
axes = axes[:, 0]
for ax, c in zip(axes, shown):
    v = values[c]
    zero = v <= 0
    ax.vlines(xs[~zero], low, v[~zero], color=LIGHT, lw=1.0, zorder=1)
    ax.plot(xs[~zero], v[~zero], "o", ms=5, color=BLUE, mec="white", mew=0.5, zorder=3)
    if zero.any():
        ax.plot(xs[zero], np.full(zero.sum(), low), "o", ms=5, mfc="white", mec=MUTED, mew=1.0, zorder=3, clip_on=False)
    ax.set_yscale("log")
    ax.set_ylim(low, high * 10)
    ax.minorticks_off()
    ax.set_title(f"{c.replace('_', ' ').capitalize()}: {share[c]:.1f}% of the reads on decoys", fontsize=9, color=INK, loc="left")
    most = int(np.argmax(v))
    ax.annotate(f"{t.library[most]} {v[most]:,.0f}", (xs[most], v[most]), xytext=(0, 6), textcoords="offset points", fontsize=8,
                color=INK, ha="center")
    ax.tick_params(axis="x", length=0)
    ax.margins(x=0.012)
    ax.grid(axis="y", color=LIGHT, lw=0.5)
    ax.set_axisbelow(True)
axes[len(axes) // 2].set_ylabel("Reads on the decoys of the class, per million reads of the library (log scale)")
axes[-1].set_xticks([p for p, _ in ticks])
axes[-1].set_xticklabels([b for _, b in ticks])
axes[-1].set_xlabel("Branch (its libraries side by side)")
fig.suptitle(f"What the decoys are: reads of {len(t)} libraries on the decoys of each class", fontsize=11, y=0.995, color=INK)
fig.subplots_adjust(hspace=0.42, top=0.93)
fig.savefig(a.figure)
plt.close(fig)
