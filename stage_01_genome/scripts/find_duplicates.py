#!/usr/bin/env python
"""Find the contigs outside the chromosomes that repeat sequence the reference already has.

Run by stage_01_genome/Snakefile (rules dup_left and dup_table). Every input is made by that workflow.

The contigs tested are the unplaced contigs of the two haplotype files and the unassigned contigs,
named as in the mapping reference (prefix dec_, vir_ or una_). One rule for all of them:

  A contig is a duplicate if at least --min-matched percent of it is matched by one other sequence
  of the reference, in alignments that each differ at --max-divergence percent of their positions
  at most.

Two steps, because a contig can repeat a chromosome or another contig:
  1  The other sequence is a chromosome of either haplotype or an organelle genome. Every contig is
     aligned to all of them at once (rule dup_align_chromosomes).
  2  The contigs left after step 1 are aligned to each other, one target contig at a time (rule
     dup_align_contigs). They are then tested from the longest to the shortest: a contig is a
     duplicate if a longer contig that is itself kept matches it. Contigs of equal length are taken
     in the order of their names. So of two contigs that repeat each other the longer one stays.

What the words mean here:
  alignments   minimap2's primary alignments (tag tp:A:P) of the contig to that one sequence: for
               each part of the contig, the place it matches best. In step 1 that is the best place
               in all chromosomes and organelles together; in step 2 the best place in that one contig.
  divergence   minimap2's `de`: mismatches and gaps over alignment columns, each gap counted once
               whatever its length. An alignment with more than --max-divergence is not counted.
  matched      the bases of the contig that these alignments cover, or the bases that they cover in
               the other sequence if that is fewer. So a long array of repeats that aligns in pieces
               onto a shorter array is matched only as far as the shorter one goes. As a percentage
               of the contig's bases that are not N.

With --left the script stops after step 1 and writes the names of the contigs that are left.

Columns of the table (one row per contig):
  contig, set, name_in_assembly   name in the reference; dec or vir (unplaced contig of that haplotype
                          file) or una (unassigned contig); name in the assembly file
  group                   for an unassigned contig, its group in unassigned_contigs.tsv (with --groups)
  length_bp, n_bp         length, and how many of its bases are N
  duplicate               yes or no. The reference is built without the contigs marked yes.
  step                    for a duplicate: 1 or 2 (see above)
  other_sequence          the sequence that matches most of the contig: for a duplicate, the one it
                          repeats; for another contig, the nearest. Empty if no alignment counts.
  same_haplotype          for an unplaced contig matched by a chromosome: yes if the chromosome is in
                          the contig's own haplotype file, no if it is in the other one
  start, end              the stretch of other_sequence from the first to the last matched base, as
                          in a BED file: start counted from 0, end not included
  contig_start, contig_end  the same for the contig: the stretch of it from the first to the last
                          base that these alignments cover
  matched_pct             the number that the rule tests (see `matched`)
  covered_pct             bases of the contig covered by these alignments, without the cap
  identity_pct            100 x (1 - divergence) of these alignments, weighted by their length
  alignments              how many alignments these are
  stretch_ratio           (end - start) / bases of the contig that are not N. About 1 for one copy
                          of one place.
  end_to_end              yes if one alignment covers the contig from its first base to its last
  mismatches, insertions, insertion_bp, largest_insertion_bp, deletions, deletion_bp,
  largest_deletion_bp     for an end_to_end contig: its differences from other_sequence. Insertions
                          are bases that the contig has and the other sequence lacks; deletions the reverse.
  aligned_chromosomes_pct share of the contig covered by any alignment of step 1, primary or not and
                          whatever its divergence
"""
import argparse
import collections
import re
import sys

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--stats", required=True, help="seqkit fx2tab -n -i -l -g -C N of the contigs")
ap.add_argument("--paf-chromosomes", required=True, help="minimap2 -c --eqx, contigs against chromosomes and organelles")
ap.add_argument("--paf-contigs", help="the same, the contigs left after step 1 against each other")
ap.add_argument("--min-matched", required=True, type=float, help="percent of the contig")
ap.add_argument("--max-divergence", required=True, type=float, help="percent of alignment columns")
ap.add_argument("--left", help="write the names of the contigs left after step 1 here, and stop")
ap.add_argument("--left-names", help="the names written by --left, to check that --paf-contigs was made from them")
ap.add_argument("--groups", help="unassigned_contigs.tsv, for the group of each unassigned contig")
ap.add_argument("--table")
ap.add_argument("--summary")
a = ap.parse_args()
MAX_DE = a.max_divergence / 100
SETS = {"dec": "unplaced, decipiens-like haplotype", "vir": "unplaced, virginea-like haplotype", "una": "unassigned"}


def read_paf(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tags = {t[:2]: t[5:] for t in f[12:]}
            rows.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), t=f[5], ts=int(f[7]), te=int(f[8]),
                             primary=tags.get("tp") == "P", de=float(tags["de"]), cg=tags.get("cg", "")))
    return pd.DataFrame(rows, columns=["q", "qlen", "qs", "qe", "t", "ts", "te", "primary", "de", "cg"])


def union(starts, ends):
    """Bases covered by at least one of these intervals."""
    total, last = 0, -1
    for s, e in sorted(zip(starts, ends)):
        if e > last:
            total += e - max(s, last)
            last = e
    return total


def cigar_counts(cg):
    n, largest = collections.Counter(), collections.Counter()
    for length, op in re.findall(r"(\d+)([=XID])", cg):
        n[op + "_bp"] += int(length)
        n[op] += 1
        largest[op] = max(largest[op], int(length))
    return dict(mismatches=n["X_bp"], insertions=n["I"], insertion_bp=n["I_bp"], largest_insertion_bp=largest["I"],
                deletions=n["D"], deletion_bp=n["D_bp"], largest_deletion_bp=largest["D"])


def matches(al, bases, max_de=None):
    """One row per other sequence: how much of the contig its counted alignments match."""
    al = al[al.primary & (al.de <= (MAX_DE if max_de is None else max_de))]
    rows = []
    for t, g in al.groupby("t"):
        covered = union(g.qs, g.qe)
        on_other = union(g.ts, g.te)
        w = g.qe - g.qs
        rows.append(dict(other_sequence=t, start=int(g.ts.min()), end=int(g.te.max()),
                         contig_start=int(g.qs.min()), contig_end=int(g.qe.max()),
                         matched_pct=min(covered, on_other) / bases * 100, covered_pct=covered / bases * 100,
                         divergence=float((g.de * w).sum() / w.sum()), alignments=len(g),
                         stretch_ratio=(g.te.max() - g.ts.min()) / bases, rows=g))
    # most matched first; then the more alike; then by name, so that the choice does not depend on file order
    return sorted(rows, key=lambda r: (-r["matched_pct"], r["divergence"], r["other_sequence"]))


def best(al, bases, max_de=None):
    m = matches(al, bases, max_de)
    return m[0] if m else None


stats = pd.read_csv(a.stats, sep="\t", header=None, names=["contig", "length_bp", "gc_pct", "n_bp"]).set_index("contig")
assert stats.index.is_unique and all(c[:3] in SETS and c[3] == "_" for c in stats.index), "contig names need the prefix of the reference"
bases = (stats.length_bp - stats.n_bp).to_dict()
chrom = read_paf(a.paf_chromosomes)
assert set(chrom.q) <= set(stats.index), "alignments of contigs that are not in --stats"
by_contig = {c: g for c, g in chrom.groupby("q")}
empty = chrom.iloc[0:0]

# ---- step 1: chromosomes and organelles
first = {c: best(by_contig.get(c, empty), bases[c]) for c in stats.index}
dup1 = {c for c, m in first.items() if m and m["matched_pct"] >= a.min_matched}
left = [c for c in stats.index if c not in dup1]

if a.left:
    with open(a.left, "w") as fh:
        fh.writelines(c + "\n" for c in left)
    sys.exit(0)

# ---- step 2: the contigs left, from the longest to the shortest, against the longer ones that are kept
if not (a.paf_contigs and a.table and a.summary):
    sys.exit("--paf-contigs, --table and --summary are needed unless --left is given")
if a.left_names:
    names = [line.strip() for line in open(a.left_names) if line.strip()]
    if names != left:
        sys.exit("the contigs left after step 1 are not those of --left-names: run rule dup_left again")
among = read_paf(a.paf_contigs)
if not (set(among.q) | set(among.t)) <= set(left):
    sys.exit("--paf-contigs has contigs that step 1 did not leave: it was made with other settings")
among = among[among.q != among.t]
among_by_contig = {c: g for c, g in among.groupby("q")}
order = sorted(left, key=lambda c: (-stats.length_bp[c], c))
second, kept, dup2 = {}, [], set()
for c in order:
    al = among_by_contig.get(c, empty)
    m = best(al[al.t.isin(kept)], bases[c])
    second[c] = m
    if m and m["matched_pct"] >= a.min_matched:
        dup2.add(c)
    else:
        kept.append(c)
duplicates = dup1 | dup2

groups = {}
if a.groups:
    g = pd.read_csv(a.groups, sep="\t").set_index("contig")
    groups = {"una_" + c: r for c, r in g.iterrows()}

# ---- the table
rows = []
for c, s in stats.iterrows():
    m1, m2 = first[c], second.get(c)
    if c in dup1:
        m, step = m1, 1
    elif c in dup2:
        m, step = m2, 2
    else:   # not a duplicate: the nearest sequence of either step
        step = None
        m = max([x for x in (m1, m2) if x], key=lambda x: x["matched_pct"], default=None)
    row = dict(contig=c, set=c[:3], name_in_assembly=c[4:], group=groups[c]["group"] if c in groups else None,
               length_bp=int(s.length_bp), n_bp=int(s.n_bp), duplicate="yes" if c in duplicates else "no", step=step,
               aligned_chromosomes_pct=round(union(by_contig[c].qs, by_contig[c].qe) / bases[c] * 100, 2) if c in by_contig else 0.0)
    if m:
        g = m["rows"]
        whole = g[(g.qs == 0) & (g.qe == s.length_bp)]
        hap = m["other_sequence"][:3]
        is_chromosome = hap in ("dec", "vir") and m["other_sequence"] not in stats.index
        row.update(other_sequence=m["other_sequence"], start=m["start"], end=m["end"],
                   contig_start=m["contig_start"], contig_end=m["contig_end"],
                   same_haplotype=("yes" if hap == c[:3] else "no") if is_chromosome and c[:3] != "una" else None,
                   matched_pct=round(m["matched_pct"], 2), covered_pct=round(m["covered_pct"], 2),
                   identity_pct=round(100 * (1 - m["divergence"]), 3), alignments=m["alignments"],
                   stretch_ratio=round(m["stretch_ratio"], 3), end_to_end="yes" if len(whole) else "no")
        if len(whole) and m["alignments"] == 1:
            row.update(cigar_counts(whole.iloc[0].cg))
    rows.append(row)
columns = ["contig", "set", "name_in_assembly", "group", "length_bp", "n_bp", "duplicate", "step", "other_sequence",
           "same_haplotype", "start", "end", "contig_start", "contig_end", "matched_pct", "covered_pct", "identity_pct", "alignments", "stretch_ratio",
           "end_to_end", "mismatches", "insertions", "insertion_bp", "largest_insertion_bp", "deletions", "deletion_bp",
           "largest_deletion_bp", "aligned_chromosomes_pct"]
table = pd.DataFrame(rows).reindex(columns=columns)
for col in ["step", "start", "end", "contig_start", "contig_end", "alignments", "mismatches", "insertions", "insertion_bp", "largest_insertion_bp",
            "deletions", "deletion_bp", "largest_deletion_bp"]:
    table[col] = table[col].astype("Int64")
table["_set"] = table.set.map(list(SETS).index)
table = table.sort_values(["_set", "length_bp", "contig"], ascending=[True, False, True]).drop(columns="_set")
table.to_csv(a.table, sep="\t", index=False, na_rep="")

# ---- the summary
t = table.set_index("contig")
dup, keep = t[t.duplicate == "yes"], t[t.duplicate == "no"]
out = []


def line(text=""):
    out.append(text)


def count(df):
    return f"{len(df)} contigs, {int(df.length_bp.sum()):,} bp"


def describe(c):
    r = t.loc[c]
    if pd.isna(r.other_sequence):
        return f"  {c}: {r.length_bp:,} bp, no alignment that counts; aligned to chromosomes at any identity {r.aligned_chromosomes_pct}%"
    text = (f"  {c}: {r.length_bp:,} bp, matched {r.matched_pct}% (covered {r.covered_pct}%), its bases "
            f"{r.contig_start + 1:,}-{r.contig_end:,} by {r.other_sequence} bases {r.start + 1:,}-{r.end:,}, identity {r.identity_pct}%, {r.alignments} alignment(s), "
            f"stretch ratio {r.stretch_ratio}; aligned to chromosomes at any identity {r.aligned_chromosomes_pct}%")
    return text + (f"; group {r.group}" if isinstance(r.group, str) else "")


line("Duplicate contigs: summary")
line("==========================")
line(f"rule: a contig is a duplicate if at least {a.min_matched:g}% of it is matched by one other sequence of the reference,")
line(f"      in alignments that each differ at {a.max_divergence:g}% of their positions at most (definitions in scripts/find_duplicates.py)")
line(f"contigs tested: {count(t)}")
line(f"duplicates: {count(dup)}; kept: {count(keep)}")
line(f"  step 1 (a chromosome or organelle matches the contig): {count(dup[dup.step == 1])}")
line(f"  step 2 (a longer contig that is kept matches it): {count(dup[dup.step == 2])}; {len(left)} contigs were left after step 1")
line()
line("By set")
is_dup = t.duplicate == "yes"
by = t.assign(set_name=t.set.map(SETS), group=t.group.fillna(""), contigs=1, bp=t.length_bp, duplicates=is_dup.astype(int),
              duplicate_bp=t.length_bp.where(is_dup, 0), kept=(~is_dup).astype(int), kept_bp=t.length_bp.where(~is_dup, 0))
by = by.groupby(["set_name", "group"], sort=False)[["contigs", "bp", "duplicates", "duplicate_bp", "kept", "kept_bp"]].sum()
line(by.to_string())
for s in ("dec", "vir"):
    x = t[t.set == s]
    line(f"{SETS[s]}: {count(x)}; duplicates {count(x[x.duplicate == 'yes'])}; kept {count(x[x.duplicate == 'no'])}")
x = t[t.set != "una"]
line(f"unplaced, both haplotypes: {count(x)}; duplicates {count(x[x.duplicate == 'yes'])}; kept {count(x[x.duplicate == 'no'])}")
x = t[t.set == "una"]
line(f"unassigned: {count(x)}; duplicates {count(x[x.duplicate == 'yes'])}; kept {count(x[x.duplicate == 'no'])}")
line()
line("What the duplicates repeat")
kind = dup.other_sequence.map(lambda o: "a contig" if o in t.index else ("a chromosome" if o[:3] in ("dec", "vir") else "an organelle genome"))
for k, g in dup.groupby(kind):
    line(f"  {k}: {count(g)}")
un = dup[(dup.set != "una") & (kind == "a chromosome")]
for same, label in (("yes", "a chromosome of their own haplotype"), ("no", "a chromosome of the other haplotype")):
    g = un[un.same_haplotype == same]
    line(f"  unplaced contigs matched by {label}: {count(g)}" + (f" ({', '.join(g.index)})" if same == "no" else ""))
for s in ("dec", "vir"):
    g = dup[(dup.set == "una") & (kind == "a chromosome") & (dup.other_sequence.str[:3] == s)]
    line(f"  unassigned contigs matched by a chromosome of the {SETS[s].split(', ')[1]}: {count(g)}")
for c in dup.index[kind != "a chromosome"]:
    line(describe(c))
line()
line("How well the duplicates match")
line(f"  matched: {dup.matched_pct.min()}% to {dup.matched_pct.max()}%; {int((dup.matched_pct >= 99.9).sum())} contigs at 99.9% or more")
line(f"  identity: {dup.identity_pct.min()}% to {dup.identity_pct.max()}%, median {dup.identity_pct.median():.3f}%; "
     f"{int((dup.identity_pct >= 99.9).sum())} contigs at 99.9% or more")
line(f"  alignments per contig: " + ", ".join(f"{n} in {k} contigs" for n, k in sorted(dup.alignments.value_counts().items())))
line(f"  stretch ratio: {dup.stretch_ratio.min()} to {dup.stretch_ratio.max()}; "
     f"{int(((dup.stretch_ratio >= 0.99) & (dup.stretch_ratio <= 1.01)).sum())} contigs within 0.99-1.01")
e = dup[(dup.end_to_end == "yes") & (dup.alignments == 1)]
line(f"  one alignment from the first base to the last: {count(e)}")
n_diff = e.mismatches + e.insertions + e.deletions
line(f"    differences per contig (mismatches + insertions + deletions): {n_diff.min()} to {n_diff.max()}, "
     f"median {(n_diff / e.length_bp * 1e5).median():.1f} per 100 kb")
line(f"    in total: {e.mismatches.sum():,} mismatches, {e.insertions.sum():,} insertions ({e.insertion_bp.sum():,} bp), "
     f"{e.deletions.sum():,} deletions ({e.deletion_bp.sum():,} bp); {n_diff.sum():,} differences in "
     f"{e.length_bp.sum() / 1e6:.2f} Mbp = {n_diff.sum() / e.length_bp.sum() * 1e6:.0f} per Mbp")
for s in ("dec", "vir", "una"):
    g = e[e.set == s]
    d = g.mismatches + g.insertions + g.deletions
    line(f"    {SETS[s]}: {count(g)}, {d.sum():,} differences ({g.mismatches.sum():,} mismatches, {g.insertions.sum():,} insertions "
         f"of {g.insertion_bp.sum():,} bp, {g.deletions.sum():,} deletions of {g.deletion_bp.sum():,} bp)")
big = e[(e.largest_insertion_bp >= 1000) | (e.largest_deletion_bp >= 1000)]
line(f"    with a single insertion or deletion of 1 kb or more: {len(big)} contigs" + "".join(
    f"\n      {c}: largest insertion {r.largest_insertion_bp:,} bp, largest deletion {r.largest_deletion_bp:,} bp" for c, r in big.iterrows()))
line("  the other duplicates (not one alignment from the first base to the last):")
for c in dup.index.difference(e.index, sort=False):
    line("  " + describe(c))
line()
line("Contigs that are kept, by how much of them is matched")
for c in keep.sort_values("matched_pct", ascending=False, na_position="last").index:
    line(describe(c))
line()
line("How much the result depends on the two settings")
line(f"  least matched duplicate: {dup.matched_pct.idxmin()}, {dup.matched_pct.min()}%")
line(f"  most matched contig that is kept: {keep.matched_pct.idxmax()}, {keep.matched_pct.max()}%")
line(f"  least identical duplicate: {dup.identity_pct.idxmin()}, {dup.identity_pct.min()}%")
line("  duplicates of step 1 with other settings (rows: at least this percentage matched; columns: divergence up to this percentage):")
cuts_m, cuts_d = [50, 60, 70, 80, 85, 90, 95, 97, 99], [0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5]
grid = pd.DataFrame(index=cuts_m, columns=cuts_d, dtype=object)
same_as_here = []
for d in cuts_d:
    m = {c: best(by_contig.get(c, empty), bases[c], d / 100) for c in stats.index}
    for cut in cuts_m:
        found = {c for c, x in m.items() if x and x["matched_pct"] >= cut}
        grid.loc[cut, d] = len(found)
        if found == dup1:
            same_as_here.append((cut, d))
line("  " + grid.to_string().replace("\n", "\n  "))
line(f"  the same {len(dup1)} contigs as with the settings used: " + ", ".join(f"{m}%/{d}%" for m, d in same_as_here))
if groups:
    line()
    line("The unassigned contigs: this rule against their groups in unassigned_contigs.tsv")
    x = t[t.set == "una"]
    line("  " + pd.crosstab(x.group, x.duplicate).to_string().replace("\n", "\n  "))
    in_ref = pd.Series({c: r["in_reference"] for c, r in groups.items()})
    differ = [c for c in x.index if (in_ref[c] == "no") != (x.duplicate[c] == "yes")]
    line(f"  contigs for which the column in_reference of that table says otherwise: {len(differ)}" + (f" ({', '.join(differ)})" if differ else ""))
with open(a.summary, "w") as fh:
    fh.write("\n".join(out) + "\n")
