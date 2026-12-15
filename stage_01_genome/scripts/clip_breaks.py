#!/usr/bin/env python
"""Positions where many reads are clipped at the same place: where the reads and the reference
part ways for more than a few bases.

Run by stage_01_genome/Snakefile (rule dis_clip_breaks) on the lists of clipped ends that
scripts/read_classes.awk writes for every library. Nothing here names a library, a branch or a
sequence, and nothing here changes the genome or filters a read.

Words used below
  clipped end   an end of an alignment (primary or supplementary) with at least a set number of
                clipped bases (config: disagreements.break_min_clip_bp). Only alignments at or
                above a set mapping quality (disagreements.break_mapq) are counted, unless stated
  break         a position and a side (L: the clipped bases lie left of the position, R: right)
                with at least --min-ends clipped ends in all libraries in use together
  share         clipped ends of the break / mean depth of the 1 kb window around it (all libraries
                in use, reads at the same mapping quality or more; from mosdepth). About the share
                of the reads over the position that end there
  beside N      within --near-n bases of a run of N (a gap or a masked stretch) or of an end of
                the sequence: reads that reach into what the reference does not have
  two-sided     an R break with an L break within --pair-bp bases after it, or the reverse: reads
                from both sides stop at the same place
  at a run      the reference has a run of at least --run-bp copies of one base within
                --context-bp bases of the break
  at a short repeat   not at a run, and the reference repeats a unit of 2 to 6 bases at least
                --repeat-copies times within --context-bp bases of the break
  elsewhere     neither: these are the breaks that can be a difference in structure
  group         as in scripts/disagreement_sites.py: chromosomes (outside masked and excluded
                stretches), stretches, unplaced, or the class of the sequence
  branches without   branches with no clipped end at the break although at least --min-expected
                were expected from the branch's share of all reads. A break with such branches
                is a difference among the branches, not an error of the assembly

  --table      one row per break
  --histogram  positions and sides by their number of clipped ends (every position with one or more)
  --summary    the numbers in words
  --figure     the two distributions: positions by number of clipped ends, and breaks by share
"""
import argparse
import bisect
import os
import re
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--breaks-dir", required=True, help="folder with <library>.breaks.tsv.gz")
ap.add_argument("--libraries", required=True)
ap.add_argument("--not-used", required=True)
ap.add_argument("--depth-dir", required=True, help="folder with <library>.Q<mapq>.regions.bed.gz (mosdepth)")
ap.add_argument("--mapq", type=int, required=True)
ap.add_argument("--reference", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--run-bp", type=int, required=True)
ap.add_argument("--repeat-copies", type=int, required=True)
ap.add_argument("--context-bp", type=int, required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--stretches", required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--min-ends", type=int, required=True)
ap.add_argument("--near-n", type=int, required=True)
ap.add_argument("--pair-bp", type=int, required=True)
ap.add_argument("--min-expected", type=float, required=True)
ap.add_argument("--share-classes", type=float, nargs="+", required=True, help="lower ends of the classes of share")
ap.add_argument("--table", required=True)
ap.add_argument("--histogram", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--figure", required=True)
a = ap.parse_args()

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)
branch_of = dict(zip(libs.library, libs.branch))
not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str).library)
used = sorted(set(libs.library) - not_used)
branches = list(dict.fromkeys(branch_of[x] for x in used))
seq_class = dict(line.rstrip("\n").split("\t") for line in open(a.sequence_classes))
fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.fai))}


def read_bed(path):
    by = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        by[f[0]].append((int(f[1]), int(f[2])))
    return {s: sorted(v) for s, v in by.items()}


stretches, n_runs = read_bed(a.stretches), read_bed(a.n_bed)


def inside(by, starts, seq, pos):
    v = by.get(seq)
    if not v:
        return False
    i = bisect.bisect_right(starts[seq], pos - 1) - 1
    return i >= 0 and v[i][1] >= pos


stretch_starts = {s: [x[0] for x in v] for s, v in stretches.items()}


def group_of(seq, pos):
    c = seq_class.get(seq, "unknown")
    part, _, rest = c.partition(":")
    if part in a.haplotypes:
        if rest == "chromosome":
            return "stretches" if inside(stretches, stretch_starts, seq, pos) else "chromosomes"
        return "unplaced"
    return c


def to_n(seq, pos):
    """Distance from the 1-based position to the nearest run of N or end of the sequence."""
    d = min(pos - 1, fai[seq] - pos)
    for b, e in n_runs.get(seq, []):
        if b < pos <= e:
            return 0
        d = min(d, abs(b + 1 - pos), abs(e - pos))
    return d


# ----------------------------------------------------------------------------- the clipped ends
frames = []
for library in used:
    f = pd.read_csv(os.path.join(a.breaks_dir, f"{library}.breaks.tsv.gz"), sep="\t", header=None,
                    names=["seq", "pos", "side", "mapq_class", "ends"], dtype={"seq": "category", "side": "category", "mapq_class": "category"})
    f["branch"] = branch_of[library]
    frames.append(f)
seq_cats = sorted(set().union(*[set(f.seq.cat.categories) for f in frames]))
for f in frames:
    f["seq"] = f.seq.cat.set_categories(seq_cats)
t = pd.concat(frames, ignore_index=True)
del frames
t["branch"] = t.branch.astype("category")
piled = {s for s in seq_cats if seq_class.get(s, "") != "decoy"}
hi = t[t.mapq_class == "hi"]
tot = hi.groupby(["seq", "pos", "side"], observed=True).ends.sum().rename("ends").reset_index()
lo = t[t.mapq_class == "lo"].groupby(["seq", "pos", "side"], observed=True).ends.sum().rename("ends_low_mapq").reset_index()
tot["on_decoy"] = ~tot.seq.isin(piled)

# positions by number of clipped ends
tot["group0"] = tot.seq.astype(str).map(lambda s: seq_class.get(s, "unknown"))
H = tot.groupby(["group0", np.minimum(tot.ends, 1000)], observed=True).size().rename("positions").reset_index()
H.columns = ["sequence_class", "clipped_ends", "positions_and_sides"]
H.to_csv(a.histogram, sep="\t", index=False)

B = tot[(tot.ends >= a.min_ends) & ~tot.on_decoy].drop(columns=["on_decoy", "group0"]).merge(lo, on=["seq", "pos", "side"], how="left")
B["ends_low_mapq"] = B.ends_low_mapq.fillna(0).astype(int)
per = hi.merge(B[["seq", "pos", "side"]], on=["seq", "pos", "side"]).groupby(["seq", "pos", "side", "branch"], observed=True).ends.sum().unstack(fill_value=0)
per = per.reindex(columns=branches, fill_value=0)
B = B.merge(per.reset_index(), on=["seq", "pos", "side"], how="left")
B["seq"] = B.seq.astype(str)

# ------------------------------------------------------------------------------- depth of windows
depth = None
branch_depth = defaultdict(float)
for library in used:
    d = pd.read_csv(os.path.join(a.depth_dir, f"{library}.Q{a.mapq}.regions.bed.gz"), sep="\t", header=None,
                    names=["seq", "start", "end", "d"], dtype={"seq": str})
    if depth is None:
        depth = d[["seq", "start", "end"]].copy()
        depth["d"] = 0.0
    depth["d"] += d.d.to_numpy()
    on_ref = d.seq.map(lambda s: seq_class.get(s, "").split(":")[0] in a.haplotypes)
    branch_depth[branch_of[library]] += float((d.d[on_ref] * (d.end[on_ref] - d.start[on_ref])).sum())
window = int((depth.end - depth.start).mode().iloc[0])
dmap = dict(zip(zip(depth.seq, depth.start), depth.d))
total_depth = sum(branch_depth.values())
branch_share = {b: branch_depth[b] / total_depth for b in branches}
on_chrom = depth.seq.map(lambda s: seq_class.get(s, "").endswith(":chromosome")) & ((depth.end - depth.start) == window)
single = float(depth.d[on_chrom].median())

B["window_depth"] = [dmap.get((s, window * ((p - 1) // window)), 0.0) for s, p in zip(B.seq, B.pos)]
B["share"] = (B.ends / B.window_depth.where(B.window_depth > 0)).round(3)
B["group"] = [group_of(s, p) for s, p in zip(B.seq, B.pos)]
B["distance_to_n_or_end"] = [to_n(s, p) for s, p in zip(B.seq, B.pos)]
B["beside_n"] = B.distance_to_n_or_end <= a.near_n
B["branches_with_ends"] = (B[branches] > 0).sum(axis=1)
B["branches_without"] = sum(((B[b] == 0) & (B.ends * branch_share[b] >= a.min_expected)).astype(int) for b in branches)

# two-sided: an R break followed within pair_bp by an L break (or an L break with an R break just before it)
B = B.sort_values(["seq", "pos", "side"]).reset_index(drop=True)
two = np.zeros(len(B), dtype=bool)
for seq, x in B.groupby("seq"):
    r = x[x.side == "R"]
    l = x[x.side == "L"]
    if len(r) == 0 or len(l) == 0:
        continue
    lp, rp = l.pos.to_numpy(), r.pos.to_numpy()
    i = np.searchsorted(lp, rp - a.pair_bp, side="left")
    hit_r = (i < len(lp)) & (lp[np.minimum(i, len(lp) - 1)] <= rp + a.pair_bp)
    j = np.searchsorted(rp, lp - a.pair_bp, side="left")
    hit_l = (j < len(rp)) & (rp[np.minimum(j, len(rp) - 1)] <= lp + a.pair_bp)
    two[r.index[hit_r]] = True
    two[l.index[hit_l]] = True
B["two_sided"] = two

# what the reference is at the break: a run of one base, a short repeat, or neither
needed = set(B.seq)
reference, name, parts = {}, None, []
with open(a.reference, "rb") as fh:
    for raw in fh:
        if raw.startswith(b">"):
            if name in needed:
                reference[name] = b"".join(parts).upper()
            if len(reference) == len(needed):
                name = None
                break
            name, parts = raw[1:].split()[0].decode(), []
        elif name in needed:
            parts.append(raw.rstrip(b"\n"))
    if name in needed:
        reference[name] = b"".join(parts).upper()
run_rx = re.compile(("|".join("%s{%d,}" % (b, a.run_bp) for b in "ACGT")).encode())
repeat_rx = re.compile(rb"([ACGT]{2,6}?)\1{%d,}" % (a.repeat_copies - 1))
context = []
for seq, pos in zip(B.seq, B.pos):
    piece = reference[seq][max(0, pos - 1 - a.context_bp):pos + a.context_bp]
    context.append("run of one base" if run_rx.search(piece) else ("short repeat" if repeat_rx.search(piece) else "elsewhere"))
B["reference_at_break"] = context
del reference

edges = sorted(a.share_classes)
labels = [f"{lo:g} to under {hi_:g}" for lo, hi_ in zip(edges[:-1], edges[1:])] + [f"{edges[-1]:g} or more"]
B["share_class"] = [labels[max(0, bisect.bisect_right(edges, x) - 1)] if x == x else "no depth" for x in B.share]
cols = ["seq", "pos", "side", "group", "ends", "ends_low_mapq", "window_depth", "share", "share_class", "reference_at_break",
        "distance_to_n_or_end", "beside_n", "two_sided", "branches_with_ends", "branches_without"] + branches
B[cols].to_csv(a.table, sep="\t", index=False)

# ------------------------------------------------------------------------------------- summary
L = []
w = L.append
w("Positions where many reads are clipped at the same place")
w("=" * 57)
w("")
w(f"Libraries in use: {len(used)}. A clipped end has the number of clipped bases and the mapping quality set in config")
w(f"(disagreements.break_min_clip_bp, .break_mapq = {a.mapq}). A break has {a.min_ends} clipped ends or more. Single-copy depth")
w(f"(median of the 1 kb windows of the chromosomes, mapping quality {a.mapq} or more): {single:.1f}.")
w("")
on_ref = tot[~tot.on_decoy]
w("1. All positions and sides with a clipped end, on the sequences that are not decoys")
w(f"   positions and sides          {len(on_ref):>12,}   clipped ends {int(on_ref.ends.sum()):>12,}")
for lo_, hi_ in ((1, 1), (2, 4), (5, a.min_ends - 1), (a.min_ends, 49), (50, 10 ** 9)):
    x = on_ref[(on_ref.ends >= lo_) & (on_ref.ends <= hi_)]
    name = f"{lo_}" if lo_ == hi_ else (f"{lo_} to {hi_}" if hi_ < 10 ** 9 else f"{lo_} or more")
    w(f"   with {name:<12} clipped ends {len(x):>12,}   clipped ends {int(x.ends.sum()):>12,}  ({100 * x.ends.sum() / on_ref.ends.sum():.1f}%)")
w("")
w(f"2. The breaks ({a.min_ends} clipped ends or more), by group")
w("   group             breaks   beside N or a sequence end   two-sided   with branches without")
for grp, x in B.groupby("group"):
    w(f"   {grp:<14} {len(x):>9,}   {int(x.beside_n.sum()):>12,}                {int(x.two_sided.sum()):>9,}   {int((x.branches_without > 0).sum()):>12,}")
w("")
C = B[(B.group == "chromosomes") & ~B.beside_n]
w(f"3. Breaks of the chromosomes (outside masked and excluded stretches, not beside N): {len(C):,}, by share of the depth")
w("   share                 breaks   two-sided   every branch has ends   with branches without")
for lab in labels + ["no depth"]:
    x = C[C.share_class == lab]
    if len(x) == 0:
        continue
    w(f"   {lab:<18} {len(x):>9,}   {int(x.two_sided.sum()):>9,}   {int((x.branches_with_ends == len(branches)).sum()):>12,}            {int((x.branches_without > 0).sum()):>12,}")
w("")
w(f"4. The same breaks by what the reference is within {a.context_bp} bases of them: a run of {a.run_bp} or more of one base,")
w(f"   a unit of 2 to 6 bases repeated {a.repeat_copies} times or more, or neither (elsewhere)")
w("   share                 breaks   at a run of one base   at a short repeat   elsewhere   elsewhere and two-sided   elsewhere with branches without")
for lab in labels + ["no depth"]:
    x = C[C.share_class == lab]
    if len(x) == 0:
        continue
    r1, r2 = int((x.reference_at_break == "run of one base").sum()), int((x.reference_at_break == "short repeat").sum())
    e = x[x.reference_at_break == "elsewhere"]
    w(f"   {lab:<18} {len(x):>9,}   {r1:>9,} ({100 * r1 / len(x):4.1f}%)   {r2:>9,} ({100 * r2 / len(x):4.1f}%)   {len(e):>9,}   {int(e.two_sided.sum()):>12,}"
      f"              {int((e.branches_without > 0).sum()):>12,}")
E = C[C.reference_at_break == "elsewhere"]
w(f"   all                {len(C):>9,}   {int((C.reference_at_break == 'run of one base').sum()):>9,} ({100 * (C.reference_at_break == 'run of one base').mean():4.1f}%)   "
  f"{int((C.reference_at_break == 'short repeat').sum()):>9,} ({100 * (C.reference_at_break == 'short repeat').mean():4.1f}%)   {len(E):>9,}   {int(E.two_sided.sum()):>12,}"
  f"              {int((E.branches_without > 0).sum()):>12,}")
w("")
strong = E[E.share >= edges[-2]]
w(f"5. The {len(strong):,} breaks elsewhere with a share of {edges[-2]:g} or more, per chromosome")
for seq, x in strong.groupby("seq"):
    w(f"   {seq:<22} {len(x):>6,}   two-sided {int(x.two_sided.sum()):>5,}   with branches without {int((x.branches_without > 0).sum()):>5,}")
with open(a.summary, "w") as out:
    out.write("\n".join(L) + "\n")

# -------------------------------------------------------------------------------------- figure
BLUE, ORANGE = "#257de0", "#f47230"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.0))
ax = axes[0]
h = on_ref.groupby(np.minimum(on_ref.ends, 1000)).size()
ax.plot(h.index, h.to_numpy(), ".", ms=4, color=BLUE)
ax.set_xscale("log")
ax.set_yscale("log")
ax.axvline(a.min_ends, color=ORANGE, lw=1, ls=(0, (4, 3)))
ax.annotate(f"a break: {a.min_ends} or more", (a.min_ends, 0.92), xycoords=("data", "axes fraction"), xytext=(5, 0), textcoords="offset points", fontsize=8)
ax.axvline(single, color=GREY, lw=1, ls=(0, (2, 2)))
ax.annotate("single-copy depth", (single, 0.80), xycoords=("data", "axes fraction"), xytext=(5, 0), textcoords="offset points", fontsize=8, color=MUTED)
ax.set_xlabel("Clipped ends at one position and side (all libraries in use)")
ax.set_ylabel("Positions and sides")
ax.set_title("Most clipped ends are alone at their position", fontsize=8.5, color=MUTED, loc="left")
ax.grid(color=LIGHT, lw=0.6)
ax.set_axisbelow(True)
ax = axes[1]
bins = np.arange(0, 2.05, 0.05)
AQUA = "#00b894"
kinds = [("run of one base", "at a run of one base", BLUE), ("short repeat", "at a short repeat", AQUA), ("elsewhere", "elsewhere", ORANGE)]
ax.hist([C.share[C.reference_at_break == k].clip(upper=2).dropna() for k, _, _ in kinds], bins=bins, stacked=True,
        color=[c for _, _, c in kinds], label=[l for _, l, _ in kinds], linewidth=0)
ax.set_yscale("log")
ax.set_xlabel("Clipped ends of the break / depth of its 1 kb window (2 = 2 or more)")
ax.set_ylabel("Breaks")
ax.set_title(f"The {len(C):,} breaks of the chromosomes that are not beside N", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8)
ax.grid(axis="y", color=LIGHT, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(a.figure)
plt.close(fig)
