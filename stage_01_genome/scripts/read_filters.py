#!/usr/bin/env python
"""What every filter on reads would keep: tables and figures from the read classes of all libraries.

Run by stage_01_genome/Snakefile (rule dis_read_filters) on the tables of scripts/read_classes.awk,
one per library. Nothing here filters a read. Nothing here names a library, a branch or a sequence.

Words used below
  read            a primary alignment: every read that mapped has exactly one
  the reads       the reads that a filter is tried on: primary alignments of the libraries in use,
                  on the sequences of the haplotypes (--haplotypes), not marked as duplicates
  clipped share   clipped bases as a percentage of the read
  differences     mismatches and bases in gaps (the NM tag) per 100 aligned bases
  central values  one value for each filter (--min-mapq, --max-clip, and "flagged as a proper
                  pair"). They are the point from which each cutoff is varied; they are settings
                  of the measurement, not decisions

Tables
  --libraries-table   one row per library, per branch and for all libraries in use: the reads, where
                      they are, and what each central filter keeps: alone, in order, and what only
                      that filter removes
  --cutoffs-table     for every cutoff that could be applied to a read, and every value of it: the
                      reads and the aligned bases that are kept. Two populations: `all` is "the
                      reads" as defined above; `others_pass` is those of them that pass the
                      central values of the other filters. One row per scope (every library, and
                      `pool` for all libraries in use)
  --clipped-table     the reads in classes of clipped share: how many, which end is clipped, and
                      what else is known about them (mapping quality, pair, differences in the part
                      that aligned, a second part aligned elsewhere)
  --classes-table     the same counts by class of sequence (haplotype chromosomes, unplaced contigs,
                      organelles, decoys ...), reads of all kinds
  --summary           the numbers in words

Figures
  --cutoffs-figure    one panel per cutoff: the value of the cutoff against the share of the reads
                      that is kept, for all libraries together and for every library
  --clipped-figure    the clipped reads: how much is clipped, at which end, and how good the rest
                      of the alignment is
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--classes-dir", required=True, help="folder with <library>.classes.tsv.gz")
ap.add_argument("--libraries", required=True, help="config/libraries.tsv")
ap.add_argument("--not-used", required=True, help="table of the libraries that are not used")
ap.add_argument("--haplotypes", nargs="+", required=True, help="parts of the reference that are the nuclear genome")
ap.add_argument("--decoy-class", default="decoy")
ap.add_argument("--min-mapq", type=int, required=True, help="central value: mapping quality at least this")
ap.add_argument("--max-clip", type=int, required=True, help="central value: clipped share at most this (%%)")
ap.add_argument("--clip-classes", type=int, nargs="+", required=True, help="upper ends of the classes of clipped share (%%)")
ap.add_argument("--libraries-table", required=True)
ap.add_argument("--cutoffs-table", required=True)
ap.add_argument("--clipped-table", required=True)
ap.add_argument("--classes-table", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--cutoffs-figure", required=True)
ap.add_argument("--clipped-figure", required=True)
a = ap.parse_args()

COLUMNS = ["kind", "read", "duplicate", "pair", "mapq", "clip_pct", "clip_end", "length", "diff", "mate_mapq",
           "sequence_class", "in_stretch", "split", "alignments", "aligned_bases"]

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)   # "NA" is a library name
branch_of = dict(zip(libs.library, libs.branch))
not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str).library)

frames = []
for path in sorted(glob.glob(os.path.join(a.classes_dir, "*.classes.tsv.gz"))):
    library = os.path.basename(path)[:-len(".classes.tsv.gz")]
    f = pd.read_csv(path, sep="\t", header=None, names=COLUMNS, keep_default_na=False,
                    dtype={"kind": "category", "pair": "category", "clip_end": "category", "diff": str, "mate_mapq": "category",
                           "sequence_class": "category"})
    f["library"] = library
    frames.append(f)
t = pd.concat(frames, ignore_index=True)
del frames
missing = sorted(set(branch_of) - set(t.library))
if missing:
    raise SystemExit(f"no read classes for: {' '.join(missing)}")
t["branch"] = t.library.map(branch_of)
t["used"] = ~t.library.isin(not_used)
t["diff"] = pd.to_numeric(t["diff"], errors="coerce").fillna(-1).astype(int)   # -1: read that did not map
t["part"] = t.sequence_class.astype(str).str.split(":").str[0]
t["hap"] = t.part.isin(a.haplotypes)

P = t[t.kind == "P"]
base = P[P.hap & (P.duplicate == 0)]          # "the reads", every library
q_ok = base.mapq >= a.min_mapq
p_ok = base.pair == "pp"
c_ok = base.clip_pct <= a.max_clip
FILTERS = [("mapq", f"mapping quality {a.min_mapq} or more", q_ok), ("pair", "proper pair", p_ok),
           ("clip", f"clipped share {a.max_clip}% or less", c_ok)]


def total(frame, mask=None, col="alignments"):
    return int(frame[col].sum() if mask is None else frame.loc[mask, col].sum())


# ------------------------------------------------------------------------------- libraries table
def scope_row(name, kind, sel_all, sel_base):
    """sel_all: rows of t in the scope; sel_base: rows of `base` in the scope."""
    x = t[sel_all]
    b = base[sel_base]
    qq, pp, cc = q_ok[sel_base], p_ok[sel_base], c_ok[sel_base]
    prim = x[x.kind == "P"]
    row = dict(
        scope=name, kind=kind,
        reads=total(x, x.kind.isin(["P", "U"])),
        not_mapped=total(x, x.kind == "U"),
        supplementary_alignments=total(x, x.kind == "S"),
        mapped=total(prim),
        on_decoys=total(prim, prim.sequence_class == a.decoy_class),
        on_other_sequences=total(prim, ~prim.hap & (prim.sequence_class != a.decoy_class)),
        on_haplotypes=total(prim, prim.hap),
        duplicates_on_haplotypes=total(prim, prim.hap & (prim.duplicate == 1)),
        the_reads=total(b),
        the_bases=total(b, col="aligned_bases"),
    )
    masks = dict(mapq=qq, pair=pp, clip=cc)
    for key, m in masks.items():
        row[f"pass_{key}"] = total(b, m)
    for key, m in masks.items():
        others = np.logical_and.reduce([v for k, v in masks.items() if k != key])
        row[f"only_{key}_removes"] = total(b, others & ~m)
    row["pass_mapq_pair"] = total(b, qq & pp)
    row["pass_all"] = total(b, qq & pp & cc)
    row["bases_pass_all"] = total(b, qq & pp & cc, col="aligned_bases")
    return row


rows = []
for library in sorted(t.library.unique()):
    rows.append(scope_row(library, "library" if library not in not_used else "library not used",
                          t.library == library, base.library == library))
for branch in sorted(t.branch[t.used].unique()):
    rows.append(scope_row(branch, "branch", t.used & (t.branch == branch), base.used & (base.branch == branch)))
rows.append(scope_row("pool", "all libraries in use", t.used, base.used))
lt = pd.DataFrame(rows)
for c in ["pass_mapq", "pass_pair", "pass_clip", "pass_mapq_pair", "pass_all"]:
    lt[c + "_pct"] = (100 * lt[c] / lt.the_reads).round(3)
lt.to_csv(a.libraries_table, sep="\t", index=False)
pool = lt[lt.scope == "pool"].iloc[0]

# --------------------------------------------------------------------------------- cutoffs table
# cutoff name -> (column, direction, mask of "the others pass")
CUTOFFS = {
    "max_clip_pct": ("clip_pct", "at_most", q_ok & p_ok),
    "min_mapq": ("mapq", "at_least", p_ok & c_ok),
    "max_differences_per_100": ("diff", "at_most", q_ok & p_ok & c_ok),
    "min_read_length": ("length", "at_least", q_ok & p_ok & c_ok),
}
cut_rows = []
scopes = [("pool", base.used)] + [(library, base.library == library) for library in sorted(base.library.unique())]
for cutoff, (col, direction, others) in CUTOFFS.items():
    for population, pmask in (("all", pd.Series(True, index=base.index)), ("others_pass", others)):
        for scope, smask in scopes:
            b = base[smask & pmask]
            g = b.groupby(col, observed=True)[["alignments", "aligned_bases"]].sum().sort_index()
            if direction == "at_most":
                kept = g.cumsum()
            else:
                kept = g[::-1].cumsum()[::-1]
            n, nb = int(g.alignments.sum()), int(g.aligned_bases.sum())
            for value, r in kept.iterrows():
                cut_rows.append((cutoff, direction, population, scope, int(value), int(r.alignments), n,
                                 round(100 * r.alignments / n, 4), int(r.aligned_bases), nb,
                                 round(100 * r.aligned_bases / nb, 4)))
ct = pd.DataFrame(cut_rows, columns=["cutoff", "direction", "population", "scope", "value", "reads_kept", "reads",
                                     "reads_kept_pct", "bases_kept", "bases", "bases_kept_pct"])
# the mapping quality of the mate has three classes
for population, pmask in (("all", pd.Series(True, index=base.index)), ("others_pass", q_ok & p_ok & c_ok)):
    for scope, smask in scopes:
        b = base[smask & pmask]
        n, nb = total(b), total(b, col="aligned_bases")
        for value, keep in ((0, b.mate_mapq.isin(["0", "1", "30"])), (1, b.mate_mapq.isin(["1", "30"])), (30, b.mate_mapq == "30")):
            k, kb = total(b, keep), total(b, keep, col="aligned_bases")
            ct.loc[len(ct)] = ["min_mate_mapq", "at_least", population, scope, value, k, n, round(100 * k / n, 4), kb, nb,
                               round(100 * kb / nb, 4)]
ct.to_csv(a.cutoffs_table, sep="\t", index=False)

# --------------------------------------------------------------------------------- clipped reads
edges = sorted(a.clip_classes)
labels = ["0"] + [f"{lo + 1}-{hi}" if hi > lo + 1 else f"{hi}" for lo, hi in zip([0] + edges[:-1], edges)]
bu = base[base.used]
klass = np.where(bu.clip_pct == 0, 0, 1 + np.searchsorted(edges, bu.clip_pct.to_numpy(), side="left"))
clip_rows = []
for i, label in enumerate(labels):
    b = bu[klass == i]
    n = total(b)
    if n == 0:
        continue
    sh = lambda m: round(100 * total(b, m) / n, 3)
    clip_rows.append(dict(
        clipped_pct=label, reads=n, share_of_the_reads_pct=round(100 * n / total(bu), 4),
        aligned_bases=total(b, col="aligned_bases"),
        end_5_pct=sh(b.clip_end == "5"), end_3_pct=sh(b.clip_end == "3"), both_ends_pct=sh(b.clip_end == "b"),
        mapq_pass_pct=sh(b.mapq >= a.min_mapq), mapq_0_pct=sh(b.mapq == 0), proper_pair_pct=sh(b.pair == "pp"),
        mapq_and_pair_pass_pct=sh((b.mapq >= a.min_mapq) & (b.pair == "pp")),
        no_difference_pct=sh(b["diff"] == 0), differences_up_to_2_pct=sh(b["diff"] <= 2),
        differences_over_5_pct=sh(b["diff"] > 5), other_part_aligned_pct=sh(b.split == 1),
        in_masked_or_excluded_pct=sh(b.in_stretch == 1),
    ))
clipped = pd.DataFrame(clip_rows)
clipped.to_csv(a.clipped_table, sep="\t", index=False)

# ------------------------------------------------------------------------- by class of sequence
tu = t[t.used]
crow = []
for cls, x in tu.groupby("sequence_class", observed=True):
    prim = x[x.kind == "P"]
    n = total(prim)
    if n == 0:
        crow.append(dict(sequence_class=cls, reads=total(x)))
        continue
    nd = prim[prim.duplicate == 0]
    m = total(nd)
    sh = lambda mask: round(100 * total(nd, mask) / max(1, m), 3)
    crow.append(dict(
        sequence_class=cls, reads=n, supplementary_alignments=total(x, x.kind == "S"),
        duplicates_pct=round(100 * total(prim, prim.duplicate == 1) / n, 3), reads_not_duplicate=m,
        mapq_pass_pct=sh(nd.mapq >= a.min_mapq), mapq_0_pct=sh(nd.mapq == 0), proper_pair_pct=sh(nd.pair == "pp"),
        mate_on_decoy_pct=sh(nd.pair == "md"), mate_not_mapped_pct=sh(nd.pair == "mu"),
        not_clipped_pct=sh(nd.clip_pct == 0), clip_pass_pct=sh(nd.clip_pct <= a.max_clip),
        no_difference_pct=sh(nd["diff"] == 0), differences_over_5_pct=sh(nd["diff"] > 5),
        pass_all_pct=sh((nd.mapq >= a.min_mapq) & (nd.pair == "pp") & (nd.clip_pct <= a.max_clip)),
    ))
ctab = pd.DataFrame(crow).sort_values("reads", ascending=False)
ctab.to_csv(a.classes_table, sep="\t", index=False)

# --------------------------------------------------------------------------------------- summary
def kept(cutoff, value, population="others_pass", scope="pool", col="reads_kept_pct"):
    r = ct[(ct.cutoff == cutoff) & (ct.population == population) & (ct.scope == scope)]
    if ct[ct.cutoff == cutoff].direction.iloc[0] == "at_most":
        r = r[r.value <= value]
        return float(r[col].max()) if len(r) else 0.0
    r = r[r.value >= value]
    return float(r[col].max()) if len(r) else 0.0


def across(cutoff, value, population="others_pass"):
    v = [kept(cutoff, value, population, s) for s in lt.scope[lt.kind == "library"]]
    return min(v), max(v)


n_used = int((lt.kind == "library").sum())
L = []
w = L.append
w("Filters on reads: what each cutoff would keep")
w("=" * 46)
w("")
w(f"Libraries in use: {n_used}. Central values: mapping quality {a.min_mapq} or more, flagged as a proper pair,")
w(f"clipped share {a.max_clip}% or less. They are where each cutoff is varied from, not decisions.")
w("")
w("1. Where the reads are (all libraries in use)")
w(f"   reads                                  {pool.reads:>15,}")
w(f"   did not map                            {pool.not_mapped:>15,}  ({100 * pool.not_mapped / pool.reads:.3f}%)")
w(f"   mapped                                 {pool.mapped:>15,}")
w(f"     on decoys                            {pool.on_decoys:>15,}  ({100 * pool.on_decoys / pool.reads:.3f}%)")
w(f"     on other sequences (organelles ...)  {pool.on_other_sequences:>15,}  ({100 * pool.on_other_sequences / pool.reads:.3f}%)")
w(f"     on the haplotypes                    {pool.on_haplotypes:>15,}  ({100 * pool.on_haplotypes / pool.reads:.3f}%)")
w(f"       of them duplicates                 {pool.duplicates_on_haplotypes:>15,}  ({100 * pool.duplicates_on_haplotypes / pool.on_haplotypes:.3f}%)")
w(f"   'the reads' below: on the haplotypes, not duplicates  {pool.the_reads:,}")
w(f"   supplementary alignments (second parts of split reads, not counted as reads)  {pool.supplementary_alignments:,}")
w("")
w("2. The three central filters on 'the reads' (all libraries in use)")
w("   filter                               passes     alone it removes   only it removes")
for key, label, _ in FILTERS:
    p = int(pool[f"pass_{key}"])
    w(f"   {label:<34} {100 * p / pool.the_reads:7.3f}%   {100 * (pool.the_reads - p) / pool.the_reads:7.3f}%          "
      f"{100 * pool[f'only_{key}_removes'] / pool.the_reads:7.3f}%")
w(f"   in order: mapping quality {100 * pool.pass_mapq / pool.the_reads:.3f}%, then proper pair "
  f"{100 * pool.pass_mapq_pair / pool.the_reads:.3f}%, then clipping {100 * pool.pass_all / pool.the_reads:.3f}%")
w(f"   aligned bases that pass all three: {100 * pool.bases_pass_all / pool.the_bases:.3f}%")
libs_only = lt[lt.kind == "library"]
v = 100 * libs_only.pass_all / libs_only.the_reads
w(f"   by library, reads that pass all three: {v.min():.2f}% ({libs_only.scope[v.idxmin()]}) to {v.max():.2f}% "
  f"({libs_only.scope[v.idxmax()]})")
w("")
w("3. Clipping cutoff: reads kept, of the reads that pass the mapping quality and pair filters")
w("   clipped share at most    all libraries   lowest library   highest library   aligned bases kept")
for x in sorted(set([0] + edges + [a.max_clip, 100])):
    lo, hi = across("max_clip_pct", x)
    w(f"   {x:>4}%                     {kept('max_clip_pct', x):8.3f}%       {lo:8.3f}%        {hi:8.3f}%         "
      f"{kept('max_clip_pct', x, col='bases_kept_pct'):8.3f}%")
w("")
w("4. Mapping quality cutoff: reads kept, of the reads that pass the pair and clipping filters")
w("   mapping quality at least   all libraries   lowest library   highest library")
for x in (0, 1, 10, 20, 30, 40, 50, 60):
    lo, hi = across("min_mapq", x)
    w(f"   {x:>4}                       {kept('min_mapq', x):8.3f}%       {lo:8.3f}%        {hi:8.3f}%")
w("")
w("5. Differences per 100 aligned bases: reads kept, of the reads that pass the three central filters")
w("   differences at most   all libraries   lowest library   highest library")
for x in (0, 1, 2, 3, 4, 5, 10, 20):
    lo, hi = across("max_differences_per_100", x)
    w(f"   {x:>4}                  {kept('max_differences_per_100', x):8.3f}%       {lo:8.3f}%        {hi:8.3f}%")
w("")
w("6. Mapping quality of the mate, and read length: reads kept, of the reads that pass the three central filters")
for x, label in ((1, "mate at mapping quality 1 or more"), (30, "mate at mapping quality 30 or more")):
    lo, hi = across("min_mate_mapq", x)
    w(f"   {label:<36} {kept('min_mate_mapq', x):8.3f}%   (libraries {lo:.3f}% to {hi:.3f}%)")
for x in sorted(ct.value[ct.cutoff == "min_read_length"].unique()):
    lo, hi = across("min_read_length", x)
    w(f"   read of {x:>3} bases or more            {kept('min_read_length', x):8.3f}%   (libraries {lo:.3f}% to {hi:.3f}%)")
w("")
w("7. The clipped reads (all libraries in use, 'the reads'): what else is known about them")
w("   clipped %      reads   % of reads  5' end  3' end  both   mapq+pair pass  no difference  over 5 per 100  other part aligned")
for _, r in clipped.iterrows():
    w(f"   {r.clipped_pct:>7} {r.reads:>12,}   {r.share_of_the_reads_pct:8.3f}  {r.end_5_pct:6.1f}  {r.end_3_pct:6.1f}  {r.both_ends_pct:5.1f}"
      f"      {r.mapq_and_pair_pass_pct:6.1f}          {r.no_difference_pct:6.1f}         {r.differences_over_5_pct:6.1f}          {r.other_part_aligned_pct:6.1f}")
w("")
w("8. By class of sequence (all libraries in use; shares are of the reads that are not duplicates)")
w("   class               reads   duplicates  mapq pass  mapq 0  proper pair  not clipped  clip pass  pass all")
for _, r in ctab.iterrows():
    if "duplicates_pct" not in r or pd.isna(r.get("duplicates_pct")):
        w(f"   {r.sequence_class:<14} {int(r.reads):>13,}")
        continue
    w(f"   {r.sequence_class:<14} {int(r.reads):>13,}   {r.duplicates_pct:7.2f}%   {r.mapq_pass_pct:7.2f}%  {r.mapq_0_pct:6.2f}%   {r.proper_pair_pct:7.2f}%"
      f"     {r.not_clipped_pct:7.2f}%   {r.clip_pass_pct:7.2f}%  {r.pass_all_pct:7.2f}%")
with open(a.summary, "w") as out:
    out.write("\n".join(L) + "\n")

# --------------------------------------------------------------------------------------- figures
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})


def curve(cutoff, population, scope, full_range):
    """Reads kept (%) at every value of the cutoff in full_range (a step function of the table)."""
    r = ct[(ct.cutoff == cutoff) & (ct.population == population) & (ct.scope == scope)].sort_values("value")
    at_most = r.direction.iloc[0] == "at_most"
    vals, pct = r.value.to_numpy(), r.reads_kept_pct.to_numpy()
    out = []
    for x in full_range:
        if at_most:
            i = np.searchsorted(vals, x, side="right") - 1
            out.append(pct[i] if i >= 0 else 0.0)
        else:
            i = np.searchsorted(vals, x, side="left")
            out.append(pct[i] if i < len(vals) else 0.0)
    return np.array(out)


panels = [
    ("max_clip_pct", "Clipped share of the read at most (%)", np.arange(0, 101), a.max_clip,
     "of the reads that pass the mapping quality and pair filters"),
    ("min_mapq", "Mapping quality at least", np.arange(0, 61), a.min_mapq,
     "of the reads that pass the pair and clipping filters"),
    ("max_differences_per_100", "Differences per 100 aligned bases at most", np.arange(0, 22), None,
     "of the reads that pass all three central filters"),
    ("min_read_length", "Read length at least (bases)", np.array(sorted(ct.value[ct.cutoff == "min_read_length"].unique())), None,
     "of the reads that pass all three central filters"),
]
library_scopes = list(lt.scope[lt.kind == "library"])
fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.6))
for ax, (cutoff, xlabel, xs, central, note) in zip(axes.ravel(), panels):
    for s in library_scopes:
        ax.plot(xs, curve(cutoff, "others_pass", s, xs), color=GREY, lw=0.6, alpha=0.7, zorder=1,
                drawstyle="steps-post" if cutoff != "min_read_length" else "default")
    y = curve(cutoff, "others_pass", "pool", xs)
    ax.plot(xs, y, color=BLUE, lw=2, zorder=3, drawstyle="steps-post" if cutoff != "min_read_length" else "default")
    if central is not None:
        ax.axvline(central, color=ORANGE, lw=1, ls=(0, (4, 3)), zorder=2)
        ax.annotate(f"central value {central}: {kept(cutoff, central):.2f}% kept", (central, 0.04), xycoords=("data", "axes fraction"),
                    xytext=(5, 0), textcoords="offset points", fontsize=8, color=INK)
    lowest = min(curve(cutoff, "others_pass", s, xs).min() for s in library_scopes)
    ax.set_ylim(np.floor(max(0.0, lowest - 0.5)), 100.05)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Reads kept (%)")
    ax.set_title(note, fontsize=8.5, color=MUTED, loc="left")
    ax.grid(axis="y", color=LIGHT, lw=0.6)
    ax.set_axisbelow(True)
axes[0, 0].plot([], [], color=BLUE, lw=2, label="all libraries in use")
axes[0, 0].plot([], [], color=GREY, lw=0.8, label="one library")
axes[0, 0].legend(loc="lower right", fontsize=8)
fig.suptitle("Reads kept at every value of each cutoff (reads on the haplotypes, duplicates left out)", fontsize=10.5, color=INK, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(a.cutoffs_figure)
plt.close(fig)

# the clipped reads
bu_c = bu[bu.clip_pct > 0]
fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
ax = axes[0]
ends = [("3", "3' end (end of the read)", BLUE), ("5", "5' end (start of the read)", ORANGE), ("b", "both ends", AQUA)]
STEP = 2     # classes of 2%: with reads of about 150 bases every class then holds three numbers of clipped bases
bottom = np.zeros(100 // STEP)
xs = np.arange(1, 101)
n_all = total(bu)
for code, label, colour in ends:
    g = bu_c[bu_c.clip_end == code].groupby("clip_pct")["alignments"].sum()
    h = (100 * g.reindex(xs, fill_value=0).to_numpy() / n_all).reshape(-1, STEP).sum(axis=1)
    ax.bar(np.arange(0, 100, STEP) + STEP / 2, h, bottom=bottom, width=STEP * 0.92, color=colour, label=label, linewidth=0)
    bottom += h
ax.set_xlabel("Clipped share of the read (%)")
ax.set_ylabel(f"Reads in each {STEP}% class (% of the reads)")
ax.set_title(f"How much is clipped ({100 * total(bu_c) / n_all:.2f}% of the reads are clipped at all)", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8)
ax.grid(axis="y", color=LIGHT, lw=0.6)
ax.set_axisbelow(True)

ax = axes[1]
xpos = np.arange(len(clipped))
series = [("mapq_and_pair_pass_pct", "pass the mapping quality and pair filters", BLUE),
          ("no_difference_pct", "aligned part has no difference", AQUA),
          ("other_part_aligned_pct", "another part of the read aligned elsewhere", ORANGE)]
for (col, label, colour), marker in zip(series, ("o", "s", "^")):
    ax.plot(xpos, clipped[col], marker=marker, ms=5, color=colour, lw=1.4, label=label, mec="white", mew=0.6)
ax.set_xticks(xpos)
ax.set_xticklabels(clipped.clipped_pct)
ax.set_ylim(0, 100)
ax.set_xlabel("Clipped share of the read (%)")
ax.set_ylabel("Reads of the class (%)")
ax.set_title("What else is known about the clipped reads", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2))
ax.grid(axis="y", color=LIGHT, lw=0.6)
ax.set_axisbelow(True)

ax = axes[2]
order = list(dict.fromkeys(libs.branch))
pos, x, ticks = {}, 0.0, []
for b in order:
    members = sorted(libs.library[libs.branch == b].unique())
    for m in members:
        pos[m] = x
        x += 1
    ticks.append((x - (len(members) + 1) / 2, b))
    x += 0.8
lib_rows = lt[lt.kind.str.startswith("library")]
over = 100 * (lib_rows.pass_mapq_pair - lib_rows.pass_all) / lib_rows.pass_mapq_pair
used_mask = (lib_rows.kind == "library").to_numpy()
px = lib_rows.scope.map(pos).to_numpy()
ax.vlines(px, 0, over, color=LIGHT, lw=1.0, zorder=1)
ax.plot(px[used_mask], over.to_numpy()[used_mask], "o", ms=5, color=BLUE, mec="white", mew=0.5, zorder=3, label="library in use")
if (~used_mask).any():
    ax.plot(px[~used_mask], over.to_numpy()[~used_mask], "o", ms=5, mfc="white", mec=MUTED, mew=1.0, zorder=3, label="library not used")
    ax.legend(fontsize=8)
ax.set_xticks([p for p, _ in ticks])
ax.set_xticklabels([b for _, b in ticks])
ax.set_ylim(0, None)
ax.set_xlabel("Library, by branch")
ax.set_ylabel(f"Clipped more than {a.max_clip}% (% of reads)")
ax.set_title("By library (of the reads that pass the other two filters)", fontsize=8.5, color=MUTED, loc="left")
ax.grid(axis="y", color=LIGHT, lw=0.6)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(a.clipped_figure)
plt.close(fig)
