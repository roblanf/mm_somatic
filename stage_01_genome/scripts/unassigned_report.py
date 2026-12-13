#!/usr/bin/env python
"""Summarise the check of the unassigned contigs: the groups, and what the short reads say about them.

Run by stage_01_genome/Snakefile (rule una_report). Arguments are named; see the rule.

The read screen (`mash screen`) gives, for each contig and each library, how many of the contig's
sketched 21-mers are in the reads, and the median number of times those are seen. That number is the
contig's 21-mer depth in the library. It is lower than the depth of reads by about 13% (a read of 151
bases holds 131 21-mers), and it counts every place in the genome that has the 21-mer.
The same is done for the chromosome on each side of every clean copy (its flanks), as controls.

For the other organism most 21-mers are not seen at all, so its 21-mer depth is estimated from the
share that is seen, as -ln(1 - share): the depth at which that share of 21-mers is expected to be
seen at least once.

Writes, in the output folder:
  unassigned_contigs_summary.txt   the numbers quoted in README.md
  unassigned_read_screen.tsv       one row per contig: share found and 21-mer depth in each library
  other_organism_by_library.tsv    21-mer depth of the other organism in each library screened
  unassigned_contigs.png           the groups, and the other organism in each library
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--table", required=True)
ap.add_argument("--libraries", required=True)
ap.add_argument("--repeats", required=True, help="megablast of each other-organism contig against itself")
ap.add_argument("--screens", required=True, nargs="+", help="mash screen output, one file per library, named <library>.tsv")
ap.add_argument("--out-dir", required=True)
a = ap.parse_args()
out_dir = Path(a.out_dir)
out_dir.mkdir(parents=True, exist_ok=True)

t = pd.read_csv(a.table, sep="\t").set_index("contig")
libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str).drop_duplicates("library").set_index("library")
copies = t[t.group == "copy"].copy()
for col in ["mismatches", "insertions", "insertion_bp", "largest_insertion_bp", "deletions", "deletion_bp",
            "largest_deletion_bp", "start", "end"]:
    copies[col] = copies[col].astype(int)
organism = t[t.group == "other_organism"]
nuclear = organism[organism.mito_rrna_genes == 0]      # a complete mitochondrial rRNA gene marks its mitochondrion
mito = organism[organism.mito_rrna_genes > 0]

share, seen = {}, {}
for f in a.screens:
    lib = Path(f).name[:-4]
    m = pd.read_csv(f, sep="\t", header=None, usecols=[1, 2, 4], names=["shared", "times_seen", "name"],
                    keep_default_na=False).set_index("name")
    s = m.shared.str.split("/", expand=True).astype(int)
    share[lib], seen[lib] = s[0] / s[1] * 100, m.times_seen
screened = sorted(share)
flank_names = [f"{c}_{side}" for c in copies.index for side in ("left", "right")]
flank_names = [n for n in flank_names if any(n in share[lib].index for lib in screened)]
names = list(t.index) + flank_names
share = pd.DataFrame(share)[screened].reindex(names).fillna(0)       # a contig with no 21-mer in the reads has no row
seen = pd.DataFrame(seen)[screened].reindex(names).fillna(0)

L = []
say = L.append
say("Unassigned contigs: summary")
say("===========================")
say(f"contigs {len(t)}, bp {t.length_bp.sum():,}, shortest {t.length_bp.min():,}, longest {t.length_bp.max():,}")
say(f"with a gap: {', '.join(f'{c} ({int(n):,} N)' for c, n in t.n_bp[t.n_bp > 0].items()) or 'none'}")
say("")
say("Groups")
g = t.groupby("group", sort=False).agg(contigs=("length_bp", "size"), bp=("length_bp", "sum"), gc_min=("gc_pct", "min"),
                                        gc_max=("gc_pct", "max"), kmers_min=("kmers_in_assembly_pct", "min"),
                                        kmers_max=("kmers_in_assembly_pct", "max"), in_reference=("in_reference", "first"))
say(g.to_string())
ref = t[t.in_reference == "yes"]
say(f"in the reference: {len(ref)} contigs, {ref.length_bp.sum():,} bp; left out: {len(t) - len(ref)} contigs, "
    f"{t.length_bp.sum() - ref.length_bp.sum():,} bp")
say(f"21-mers of the file not in the assembly, estimated: {((1 - t.kmers_in_assembly_pct / 100) * t.length_bp).sum() / 1e6:.2f} Mbp")
say("")
say("Copies")
for h, c in copies.groupby("haplotype"):
    say(f"  {h}: {len(c)} contigs, {c.length_bp.sum():,} bp")
say(f"  length: {copies.length_bp.min():,} to {copies.length_bp.max():,}, median {int(copies.length_bp.median()):,}")
say(f"  not on a chromosome: {', '.join(f'{c} on {s}' for c, s in copies.sequence[~copies.sequence.str.startswith('Chr')].items()) or 'none'}")
events = copies.mismatches + copies.insertions + copies.deletions
say(f"  differences per contig (mismatches + insertions + deletions): {events.min()} to {events.max()}, "
    f"median {(events / copies.length_bp * 1e5).median():.1f} per 100 kb")
say(f"  in total: {copies.mismatches.sum()} mismatches, {copies.insertions.sum()} insertions ({copies.insertion_bp.sum():,} bp), "
    f"{copies.deletions.sum()} deletions ({copies.deletion_bp.sum():,} bp); {events.sum()} differences in "
    f"{copies.length_bp.sum() / 1e6:.2f} Mbp = {events.sum() / copies.length_bp.sum() * 1e6:.0f} per Mbp; "
    f"{(copies.insertions.sum() + copies.deletions.sum()) / events.sum() * 100:.0f}% insertions or deletions")
big = copies[(copies.largest_deletion_bp >= 1000) | (copies.largest_insertion_bp >= 1000)]
say(f"  single insertions or deletions of 1 kb or more: "
    + (", ".join(f"{c} (largest insertion {r.largest_insertion_bp:,}, largest deletion {r.largest_deletion_bp:,})"
                 for c, r in big.iterrows()) or "none")
    + f"; together {big.largest_insertion_bp[big.largest_insertion_bp >= 1000].sum() + big.largest_deletion_bp[big.largest_deletion_bp >= 1000].sum():,} bp")
say(f"  identity to their stretch of chromosome: {copies.identity_pct.min():.2f}-{copies.identity_pct.max():.2f}%")
say(f"  other haplotype, primary alignments: aligned over {copies.other_haplotype_aligned_pct.median():.0f}% of the contig (median; range "
    f"{copies.other_haplotype_aligned_pct.min():.0f}-{copies.other_haplotype_aligned_pct.max():.0f}), identity "
    f"{copies.other_haplotype_identity_pct.median():.1f}% (median; range {copies.other_haplotype_identity_pct.min():.1f}-"
    f"{copies.other_haplotype_identity_pct.max():.1f})")
for c, r in t[t.group == "copy_lower_quality"].iterrows():
    say(f"  lower quality: {c}, {r.length_bp:,} bp, {r.haplotype} {r.sequence} bases {int(r.start) + 1:,}-{int(r.end):,}, "
        f"identity {r.identity_pct:.2f}%, {r.kmers_in_assembly_pct}% of 21-mers in the assembly")
say("")
say("Other groups")
for c, r in t[~t.group.str.startswith("copy")].iterrows():
    say(f"  {c}: {r.group}, {r.length_bp:,} bp, GC {r.gc_pct}, 21-mers in assembly {r.kmers_in_assembly_pct}%, "
        f"aligned dec/vir/organelles/other contigs {r.aligned_dec_pct}/{r.aligned_vir_pct}/{r.aligned_organelles_pct}/"
        f"{r.aligned_other_contigs_pct}%, rRNA genes {r.rrna_genes}, mito rRNA genes complete/partial "
        f"{r.mito_rrna_genes}/{r.mito_rrna_partial}, telomere windows {r.telomere_windows} of {r.windows_10kb}, "
        f"adapter ends {r.nanopore_adapter_ends}")
    if r.rrna_genes:
        say(f"      rRNA genes by kind: {r.rrna_genes_by_type}"
            + (f"; median distance between 18S genes {int(r.rrna_unit_spacing_bp):,} bp" if pd.notna(r.rrna_unit_spacing_bp) else ""))
    if r.group == "rdna":
        say(f"      aligned mostly to {r.main_sequence_dec} in dec ({r.main_sequence_dec_pct}% of the contig) and "
            f"{r.main_sequence_vir} in vir ({r.main_sequence_vir_pct}%)")
say(f"  contigs with a Nanopore adapter at an end, all groups: {', '.join(t.index[t.nanopore_adapter_ends > 0])}")
rep = pd.read_csv(a.repeats, sep="\t", header=None, names=["contig", "qstart", "qend", "sstart", "send", "pident", "length"])
say("  repeats within the other-organism contigs (megablast of each against itself; pairs of matching stretches):")
for c in organism.index:
    r = rep[rep.contig == c]
    say(f"    {c}: {len(r)} pairs" + (f", longest {r.length.max():,} bp at {r.pident[r.length.idxmax()]:.1f}% identity" if len(r) else ""))
say("")
say(f"Read screen ({len(screened)} libraries: {', '.join(screened)})")
say(f"  controls: {len(flank_names)} flanks of {len(copies)} copies")
say("  share of 21-mers found in the reads (%), and 21-mer depth; medians over contigs:")
for lib in screened:
    say(f"    {lib}: controls {share.loc[flank_names, lib].median():.1f}%, depth {seen.loc[flank_names, lib].median():.0f}; "
        f"copies {share.loc[copies.index, lib].median():.1f}% (range {share.loc[copies.index, lib].min():.1f}-"
        f"{share.loc[copies.index, lib].max():.1f}), depth {seen.loc[copies.index, lib].median():.0f}")
for c in t.index[t.group.isin(["copy_lower_quality", "rdna", "telomere"])]:
    say(f"  {c} ({t.group[c]}): share {share.loc[c].min():.1f}-{share.loc[c].max():.1f}%, 21-mer depth "
        f"{seen.loc[c].min():.0f}-{seen.loc[c].max():.0f}")
say("  21-mer depth of each copy against that of its flanks, the leaves of a branch added up:")
for branch, group in libs.loc[screened].groupby("branch"):
    if len(group) < 3:
        continue
    cols = list(group.index)
    left = pd.Series({c: seen.loc[f"{c}_left", cols].sum() for c in copies.index if f"{c}_left" in flank_names})
    right = pd.Series({c: seen.loc[f"{c}_right", cols].sum() for c in copies.index if f"{c}_right" in flank_names})
    both = left.index.intersection(right.index)
    copy = seen.loc[copies.index, cols].sum(axis=1)
    clean = lambda x: x.replace([np.inf, -np.inf], np.nan).dropna()
    # a copy against the mean of its flanks
    flank = pd.concat([left, right], axis=1).mean(axis=1)
    ratio = clean(copy[flank.index] / flank)
    # like against like: a copy against one flank, and one flank against the other
    one = clean(pd.concat([copy[left.index] / left, copy[right.index] / right]))
    null = clean(pd.concat([left[both] / right[both], right[both] / left[both]]))
    pair = pd.concat([left[both], right[both]], axis=1)
    twofold = clean(pair.max(axis=1) / pair.min(axis=1))
    say(f"    branch {branch} ({', '.join(cols)}):")
    say(f"      copy / mean of its flanks: median {ratio.median():.2f}, quartiles {ratio.quantile(.25):.2f}-"
        f"{ratio.quantile(.75):.2f}, 2 or more in {(ratio >= 2).sum()} of {len(ratio)} copies ({(ratio >= 2).mean() * 100:.1f}%)")
    say(f"      copy / one flank ({len(one)} ratios): median {one.median():.2f}, quartiles {one.quantile(.25):.2f}-"
        f"{one.quantile(.75):.2f}, 2 or more in {(one >= 2).mean() * 100:.1f}%")
    say(f"      one flank / the other ({len(null)} ratios, each pair both ways): median {null.median():.2f}, quartiles "
        f"{null.quantile(.25):.2f}-{null.quantile(.75):.2f}, 2 or more in {(null >= 2).mean() * 100:.1f}%; "
        f"pairs of flanks that differ twofold or more: {(twofold >= 2).sum()} of {len(twofold)} ({(twofold >= 2).mean() * 100:.1f}%)")

# the other organism: 21-mer depth from the share of its 21-mers found, d = -ln(1 - share)
depth = -np.log(1 - (share.loc[nuclear.index] / 100).clip(upper=0.9999))
by_lib = pd.DataFrame({          # every column is a Series indexed by library, so they line up by name
    "branch": libs.loc[screened, "branch"],
    "nuclear_contigs": pd.Series(len(nuclear), index=screened),
    "share_found_pct_median": share.loc[nuclear.index].median().round(1),
    "share_found_pct_min": share.loc[nuclear.index].min().round(1),
    "share_found_pct_max": share.loc[nuclear.index].max().round(1),
    "kmer_depth_median": depth.median().round(2),
    "kmer_depth_min": depth.min().round(2),
    "kmer_depth_max": depth.max().round(2),
    "mito_contig_kmer_depth": seen.loc[mito.index].sum().astype(int),
    "plant_flanks_kmer_depth": seen.loc[flank_names].median().round().astype(int),
}).rename_axis("library").reset_index().sort_values(["kmer_depth_median", "library"])
by_lib.to_csv(out_dir / "other_organism_by_library.tsv", sep="\t", index=False)
say("")
say("Other organism in each library (21-mer depth; the plant's flanks for comparison)")
say(by_lib.to_string(index=False))
if len(mito) and len(screened) > 2:
    say(f"  21-mer depth of the nuclear contigs against that of the mitochondrial contig: r = "
        f"{np.corrcoef(by_lib.kmer_depth_median, by_lib.mito_contig_kmer_depth)[0, 1]:.3f}")
(out_dir / "unassigned_contigs_summary.txt").write_text("\n".join(L) + "\n")

wide = pd.concat([t[["group"]], share.loc[t.index].round(1).add_prefix("share_pct_"),
                  seen.loc[t.index].astype(int).add_prefix("kmer_depth_")], axis=1)
wide.to_csv(out_dir / "unassigned_read_screen.tsv", sep="\t")

# ------------------------------------------------------------------------------------ figure
INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE = "#257de0", "#f47230"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [1.15, 1], "wspace": 0.32})

out = t[t.in_reference == "no"]
ax.scatter(out.gc_pct, out.kmers_in_assembly_pct, s=34, marker="o", color=BLUE, edgecolor="white", linewidth=0.8,
           label=f"Copy of assembled sequence ({len(out)}): left out", zorder=3)
ax.scatter(ref.gc_pct, ref.kmers_in_assembly_pct, s=40, marker="s", color=ORANGE, edgecolor="white", linewidth=0.8,
           label=f"Not a copy ({len(ref)}): added to the reference", zorder=3)
labels = []          # x, y, text, side of the point on which the text goes
for c, r in ref[ref.group.isin(["rdna", "telomere"])].iterrows():
    labels.append((r.gc_pct, r.kmers_in_assembly_pct, *{"rdna": ("rDNA array", "left"), "telomere": ("telomere array", "right")}[r.group]))
if len(nuclear):
    labels.append((nuclear.gc_pct.min(), nuclear.kmers_in_assembly_pct.mean(), f"other organism: {len(nuclear)} contigs", "left"))
for c, r in mito.iterrows():
    labels.append((r.gc_pct, r.kmers_in_assembly_pct, "its mitochondrion", "right"))
for x, y, text, side in labels:
    ax.annotate(text, (x, y), xytext=(9 if side == "right" else -9, 0), textcoords="offset points",
                ha="left" if side == "right" else "right", va="center", color=INK, fontsize=8.5)
ax.set_xlim(t.gc_pct.min() - 2, t.gc_pct.max() + 2)
ax.set_xlabel("GC content of the contig (%)")
ax.set_ylabel("Its 21-mers that are also in the assembly (%)")
ax.set_ylim(-6, 106)
ax.grid(color=GRID, linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.5), frameon=False, fontsize=8.5, handletextpad=0.3)
ax.set_title(f"The {len(t)} unassigned contigs", loc="left", color=INK, fontsize=10)

y = np.arange(len(by_lib))
bx.hlines(y, by_lib.kmer_depth_min, by_lib.kmer_depth_max, color=ORANGE, linewidth=2, zorder=2)
bx.scatter(by_lib.kmer_depth_median, y, s=44, marker="s", color=ORANGE, edgecolor="white", linewidth=0.8, zorder=3)
bx.set_yticks(y)
bx.set_yticklabels(by_lib.library, color=INK)
bx.set_xlim(left=0)
bx.set_xlabel(f"21-mer depth of the other organism (×): median and range of its {len(nuclear)} contigs")
bx.grid(axis="x", color=GRID, linewidth=0.8, zorder=0)
bx.set_axisbelow(True)
bx.tick_params(axis="y", length=0)
bx.set_title("The other organism in the short reads of eight libraries" if len(screened) == 8 else
             f"The other organism in the short reads of {len(screened)} libraries", loc="left", color=INK, fontsize=10)
fig.savefig(out_dir / "unassigned_contigs.png", dpi=200, bbox_inches="tight", facecolor="white")
