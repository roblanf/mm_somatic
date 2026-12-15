#!/usr/bin/env python
"""The depth of a position against what the reads show there: one more cutoff measured before
anything is decided. Run by stage_01_genome/Snakefile (rule dis_depth).

The tables of scripts/disagreement_sites.py call a site `normal` in depth between two limits
(disagreements.depth_low and depth_high, as multiples of the single-copy depth). This script
shows what any other pair of limits would do. The words (site, share, kind, what the branches
say, single-copy depth) are defined at the top of scripts/disagreement_sites.py.

Everything is for the chromosomes of the haplotypes under the central setting, and here the
excluded stretches are counted too, so that sites and positions are counted over the same
sequence. The depth of a position is the number of reads counted there (all alleles). For an
insertion or deletion it is the number of reads that the pileup counts at that record, which is
a little lower than at the positions beside it.

Classes of site:
  substitutions, 90% or more       one alternative at 90% or more of the reads
  indels, 90% or more              the same, for every kind of insertion and deletion
  clean differences among branches substitutions at which every branch judges, and each branch
                                   agrees or keeps the reference: sites that a limit should keep.
                                   A branch judges with --branch-min-reads reads, so there are
                                   none at a depth where the branches have fewer reads than that
  other substitutions, 10 to 90%   substitutions at a middle share that are not clean differences

  --table    per class of relative depth (--step wide; the last holds everything from --top up):
             positions, and sites of each class
  --summary  the positions and the sites that a lower and an upper limit keep, as text
  --figure   positions by depth; sites per Mbp at each depth; what a lower and an upper limit keep
"""
import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sites", required=True, help="sites.tsv.gz of disagreement_sites.py")
ap.add_argument("--depth", required=True, help="positions by depth of the central setting: sequence, depth, positions")
ap.add_argument("--fai", required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--branch-min-reads", type=int, required=True)
ap.add_argument("--share", type=float, required=True, help="share (%%) from which a site counts as a candidate for a change")
ap.add_argument("--depth-low", type=float, required=True, help="the lower limit used in the other tables")
ap.add_argument("--depth-high", type=float, required=True, help="the upper limit used in the other tables")
ap.add_argument("--step", type=float, required=True, help="width of a class of relative depth")
ap.add_argument("--top", type=float, required=True, help="the last class holds every relative depth from here up")
ap.add_argument("--lower-tried", type=float, nargs="+", required=True, help="lower limits listed in the summary")
ap.add_argument("--upper-tried", type=float, nargs="+", required=True, help="upper limits listed in the summary")
ap.add_argument("--table", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--figure", required=True)
a = ap.parse_args()

# ------------------------------------------------------------------------------ the chromosomes
seq_class = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.sequence_classes) if line.strip())
chromosomes = {s for s, c in seq_class.items()
               if c.partition(":")[0] in a.haplotypes and c.partition(":")[2] == "chromosome"}
if not chromosomes:
    sys.exit("no chromosome among the sequence classes")
length = sum(int(f[1]) for f in (line.split("\t") for line in open(a.fai)) if f[0] in chromosomes)
length -= sum(int(f[2]) - int(f[1]) for f in (line.split("\t") for line in open(a.n_bed)) if f[0] in chromosomes)

# ------------------------------------------------------------------------- positions by depth
dt = pd.read_csv(a.depth, sep="\t", header=None, names=["seq", "depth", "positions"])
dt = dt[dt.seq.isin(chromosomes)].groupby("depth").positions.sum()
depths = np.concatenate([[0], dt.index.to_numpy()])
counts = np.concatenate([[length - int(dt.sum())], dt.to_numpy()])      # positions without any read
order = np.argsort(depths, kind="stable")
depths, counts = depths[order], counts[order]
single = int(depths[np.searchsorted(np.cumsum(counts), counts.sum() / 2)])
if single <= 0:
    sys.exit("single-copy depth is 0")

n_bins = int(round(a.top / a.step)) + 1
edges = np.round(np.arange(n_bins) * a.step, 6)


def bin_of(depth):
    """Class of relative depth of a number of reads. Whole numbers are used, so that a depth that
    is exactly on a limit falls on the same side for positions and for sites."""
    return np.minimum(np.floor(np.asarray(depth) * round(1 / a.step) / single + 1e-9).astype(int), n_bins - 1)


T = pd.DataFrame({"relative_depth_from": edges})
T["relative_depth_to"] = [f"{e + a.step:.2f}" for e in edges[:-1]] + ["any"]
T["positions"] = np.bincount(bin_of(depths), weights=counts, minlength=n_bins).astype(np.int64)

# ---------------------------------------------------------------------------------- the sites
S = pd.read_csv(a.sites, sep="\t", usecols=["seq", "kind", "reads", "one_alternative_pct", "branches_say", "branches_low"],
                keep_default_na=False)
S = S[S.seq.isin(chromosomes)]
sub = (S.kind == "substitution").to_numpy()
clean = sub & (S.branches_say == "branches differ").to_numpy() & (S.branches_low == 0).to_numpy()
high = (S.one_alternative_pct >= a.share).to_numpy()
middle = ((S.one_alternative_pct >= 10) & (S.one_alternative_pct < a.share)).to_numpy()
CLASSES = [
    ("substitutions_at_share", f"substitutions, {a.share:g}% or more", sub & high),
    ("indels_at_share", f"indels, {a.share:g}% or more", ~sub & high),
    ("clean_differences", "clean differences among branches", clean),
    ("other_substitutions_middle", f"other substitutions, 10 to {a.share:g}%", sub & middle & ~clean),
]
site_bin = bin_of(S.reads.to_numpy())
for key, _, mask in CLASSES:
    T[key] = np.bincount(site_bin[mask], minlength=n_bins)
T.to_csv(a.table, sep="\t", index=False)

# --------------------------------------------------------- what a pair of limits would keep
KEYS = ["positions"] + [k for k, _, _ in CLASSES]
LABEL = dict([("positions", "positions")] + [(k, l) for k, l, _ in CLASSES])
total = {k: int(T[k].sum()) for k in KEYS}


def kept(low, high_):
    """Share (%) of each column between two limits of relative depth, both included in whole classes."""
    i, j = int(round(low / a.step)), int(round(high_ / a.step)) if high_ is not None else n_bins
    return {k: 100 * float(T[k].iloc[i:j].sum()) / max(1, total[k]) for k in KEYS}


out = []
w = out.append
w("The depth of a position against what the reads show there")
w("===========================================================")
w("")
w(f"Chromosomes of the haplotypes, central setting, excluded stretches counted: {length:,} positions that are not N.")
w(f"Single-copy depth: {single}. Relative depth is the reads counted at a position over that number,")
w(f"in classes {a.step:g} wide. The other tables call a depth of {a.depth_low:g} to {a.depth_high:g} normal.")
w("")
w("1. Sites of each class, and where they are")
w(f"   {'class':<36} {'sites':>9}   {'below ' + format(a.depth_low, 'g'):>10}   {'normal':>8}   {'above ' + format(a.depth_high, 'g'):>10}")
lo_i, hi_i = int(round(a.depth_low / a.step)), int(round(a.depth_high / a.step))
for k in KEYS:
    col = T[k]
    w(f"   {LABEL[k]:<36} {total[k]:>13,}   {100 * col.iloc[:lo_i].sum() / max(1, total[k]):>9.2f}%   "
      f"{100 * col.iloc[lo_i:hi_i].sum() / max(1, total[k]):>7.2f}%   {100 * col.iloc[hi_i:].sum() / max(1, total[k]):>9.2f}%")
w("")
w("2. Sites per Mbp of positions, in bands of relative depth")
bands = [(0, a.depth_low / 2), (a.depth_low / 2, a.depth_low), (a.depth_low, 0.75), (0.75, 1.25), (1.25, a.depth_high),
         (a.depth_high, 2.0), (2.0, None)]
w(f"   {'relative depth':<16} {'positions':>14}" + "".join(f"   {LABEL[k][:30]:>30}" for k in KEYS[1:]))
for low, high_ in bands:
    i, j = int(round(low / a.step)), int(round(high_ / a.step)) if high_ is not None else n_bins
    pos = int(T.positions.iloc[i:j].sum())
    name = f"{low:g} to {high_:g}" if high_ is not None else f"{low:g} or more"
    w(f"   {name:<16} {pos:>14,}" + "".join(f"   {1e6 * T[k].iloc[i:j].sum() / max(1, pos):>30.2f}" for k in KEYS[1:]))
w("")
w(f"3. What a lower limit keeps (%), with the upper limit at {a.depth_high:g}")
w(f"   {'lower limit':<12}" + "".join(f"   {LABEL[k][:30]:>30}" for k in KEYS))
for low in a.lower_tried:
    v = kept(low, a.depth_high)
    w(f"   {low:<12g}" + "".join(f"   {v[k]:>30.2f}" for k in KEYS))
w("")
w(f"4. What an upper limit keeps (%), with the lower limit at {a.depth_low:g}")
w(f"   {'upper limit':<12}" + "".join(f"   {LABEL[k][:30]:>30}" for k in KEYS))
for high_ in a.upper_tried:
    v = kept(a.depth_low, high_)
    w(f"   {high_:<12g}" + "".join(f"   {v[k]:>30.2f}" for k in KEYS))
v = kept(a.depth_low, None)
w(f"   {'none':<12}" + "".join(f"   {v[k]:>30.2f}" for k in KEYS))
w("")
w(f"   A branch judges a site with {a.branch_min_reads} reads or more, so a clean difference needs "
  f"{a.branch_min_reads} reads in every branch:")
w("   there are none at a depth where the branches have fewer, whatever the lower limit.")
open(a.summary, "w").write("\n".join(out) + "\n")

# ---------------------------------------------------------------------------------- the figure
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})
COLOUR = dict(zip(KEYS, [GREY, BLUE, ORANGE, AQUA, YELLOW]))
mid = edges + a.step / 2


def band(ax):
    ax.axvspan(a.depth_low, a.depth_high, color=LIGHT, alpha=0.45, lw=0, zorder=0)


def grid(ax):
    ax.grid(axis="y", color=LIGHT, lw=0.6)
    ax.set_axisbelow(True)


fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
fig.subplots_adjust(hspace=0.42, wspace=0.24, bottom=0.14)

ax = axes[0, 0]
band(ax)
ax.bar(mid[:-1], 100 * T.positions.iloc[:-1] / total["positions"], width=a.step * 0.86, color=GREY)
ax.set_xlim(0, a.top)
ax.set_xlabel(f"Depth of the position (1 = single-copy depth, {single} reads)")
ax.set_ylabel(f"Positions per class of {a.step:g} (%)")
ax.set_title(f"Positions of the chromosomes by depth ({100 * T.positions.iloc[-1] / total['positions']:.2f}% are at {a.top:g} or more)",
             fontsize=8.5, color=MUTED, loc="left")
ax.set_ylim(0, ax.get_ylim()[1] * 1.1)
ax.text((a.depth_low + a.depth_high) / 2, ax.get_ylim()[1] * 0.985, f"{a.depth_low:g} to {a.depth_high:g}", ha="center", va="top",
        fontsize=8, color=MUTED)
grid(ax)

ax = axes[0, 1]
band(ax)
for k in KEYS[1:]:
    pos = T.positions.iloc[:-1].to_numpy()
    ok = pos >= 20_000                        # a rate over fewer positions than this is noise
    rate = np.where(ok, 1e6 * T[k].iloc[:-1].to_numpy() / np.maximum(pos, 1), np.nan)
    rate[rate == 0] = np.nan
    ax.plot(mid[:-1], rate, color=COLOUR[k], lw=2, marker="o", ms=3, label=LABEL[k])
ax.set_yscale("log")
ax.set_xlim(0, a.top)
ax.set_xlabel("Depth of the site (1 = single-copy depth)")
ax.set_ylabel("Sites per Mbp of positions at that depth (log scale)")
ax.set_title("How often each class of site occurs at each depth", fontsize=8.5, color=MUTED, loc="left")
grid(ax)

for ax, side in ((axes[1, 0], "lower"), (axes[1, 1], "upper")):
    xs = edges[edges <= 1.0] if side == "lower" else edges[edges >= 1.0]
    for k in KEYS:
        ys = [kept(x, a.depth_high)[k] if side == "lower" else kept(a.depth_low, x)[k] for x in xs]
        ax.plot(xs, ys, color=COLOUR[k], lw=2, label=LABEL[k])
    ax.axvline(a.depth_low if side == "lower" else a.depth_high, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_ylim(0, 102)
    ax.set_xlabel(f"Cutoff: depth at {'least' if side == 'lower' else 'most'} (1 = single-copy depth)")
    ax.set_ylabel("Kept (%)")
    other = f"the upper limit at {a.depth_high:g}" if side == "lower" else f"the lower limit at {a.depth_low:g}"
    ax.set_title(f"What {'a lower' if side == 'lower' else 'an upper'} limit keeps, with {other}", fontsize=8.5, color=MUTED, loc="left")
    grid(ax)
handles, labels = axes[1, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=8, handlelength=1.6, columnspacing=1.6)
fig.savefig(a.figure)
