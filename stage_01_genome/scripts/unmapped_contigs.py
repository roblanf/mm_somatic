#!/usr/bin/env python
"""One row per contig of an assembly of the reads that did not map, and which contigs become decoys.

Run by stage_01_genome/Snakefile (rule unm_contig_table), once per assembly (--set). Every input
is made by that workflow. Nothing here names a library, a sequence or a position.

THE WORDS
  contig          a contig that MEGAHIT assembled from the collected read pairs of all libraries
  kinds of read   neither        a read of a pair in which neither end had mapped to the reference
                  one_unmapped   the read that had not mapped, of a pair in which the other end had
                  one_mapped     the read that had mapped: it is sequence of the reference
  piece           a stretch of --piece-bp bases of a contig (rule unm_pieces), mapped to the
                  reference like a read
  copy piece      a piece of which at least --piece-min-aligned bases align to the reference with
                  no more than --piece-max-differences differences (NM: mismatches and gap bases),
                  as a percentage of the aligned bases. Mapping quality is not asked: a copy of a
                  repeat is a copy.
  copy stretch    the bases of a contig covered by the aligned part of a copy piece. A read from
                  the reference would fit there as well as at its own place.
  duplicate       the rule of scripts/find_duplicates.py for contigs outside the chromosomes: at
                  least --min-matched percent of the contig is matched by one sequence of the
                  reference, in primary alignments (minimap2, rule unm_align_reference) that each
                  differ at --max-divergence percent of their positions at most (minimap2's `de`).
                  Matched: the bases of the contig that these alignments cover, or the bases they
                  cover in the other sequence if that is fewer.

THE RULE FOR DECOYS
A contig becomes a decoy unless one of these holds; the first that holds is its reason:
  short               it is shorter than --min-bp
  duplicate           it is a duplicate of reference sequence (see above)
  low_complexity      more than --max-low-complexity percent of it is low-complexity sequence
  short_after_masking fewer than --min-bp of its bases are outside its copy stretches
In a decoy the copy stretches are masked (replaced by N; --mask lists them), so that the decoy
never offers a read from the reference a second place. The contig keeps its length.

COLUMNS OF --table
  contig, megahit_name
  circular              yes if MEGAHIT marks the contig as a closed circle (flag 3)
  kmer_depth            MEGAHIT's multi: mean depth of the contig's k-mers in the assembled reads
  length_bp, gc_pct
  low_complexity_pct    bases in dustmasker's low-complexity stretches, % of the contig
  rrna_genes            rRNA genes that barrnap finds, by its set of models, e.g. euk:18S,28S
  reads_neither, reads_one_unmapped, reads_one_mapped
                        reads of each kind that map back to the contig, all libraries together
                        (primary alignments)
  depth                 bases of the reads of kinds neither and one_unmapped on the contig,
                        divided by its length
  mapped_end_pct        reads_one_mapped as % of all reads on the contig
  libraries             libraries with at least one read of kinds neither or one_unmapped on it
  top_library, top_library_pct
                        the library with most of those reads, and its share of them
  branches, top_branch, top_branch_pct
                        the same for the branches of the libraries in use
  anchored_reads        reads of kind one_unmapped on the contig (their mate sits in the reference)
  anchor, anchor_pct    the window of 10 kb of the reference that holds most of those mates
                        (sequence:start, counted from 0), and its share of them
  pieces, pieces_mapped_pct
                        pieces of the contig, and the share of them that map to the reference at
                        all (also poorly)
  copy_bp, copy_pct     bases in copy stretches, and % of the contig
  copy_of               the part of the reference (prefix of the sequence name) that most copy
                        pieces map to
  matched_pct, matched_identity_pct, matched_sequence
                        the duplicate rule's numbers for the sequence of the reference that matches
                        most of the contig (empty if no alignment counts)
  unmasked_bp           length_bp minus copy_bp: what a decoy made of this contig would offer
  decoy                 yes or no
  left_out_because      the reason, for a contig that is not a decoy

--reads-per-library: reads of kinds neither and one_unmapped on each contig, one column per library.
--mask: the copy stretches of all contigs, as a BED file (start counted from 0, end not included).
"""
import argparse
import gzip
import os
import re

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--set", required=True)
ap.add_argument("--libraries", required=True)
ap.add_argument("--not-used", default="")
ap.add_argument("--reads-table", required=True, help="unmapped_reads.tsv: what was collected per library")
ap.add_argument("--names", required=True)
ap.add_argument("--stats", required=True)
ap.add_argument("--dust", required=True)
ap.add_argument("--rrna", required=True, nargs="+")
ap.add_argument("--pieces", required=True)
ap.add_argument("--piece-min-aligned", type=int, required=True)
ap.add_argument("--piece-max-differences", type=float, required=True, help="percent of the aligned bases")
ap.add_argument("--paf", required=True)
ap.add_argument("--min-matched", type=float, required=True)
ap.add_argument("--max-divergence", type=float, required=True)
ap.add_argument("--back-dir", required=True, help="holds <library>.counts.tsv.gz and <library>.anchors.tsv.gz")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--min-bp", type=int, required=True)
ap.add_argument("--max-low-complexity", type=float, required=True)
ap.add_argument("--table", required=True)
ap.add_argument("--reads-per-library", required=True)
ap.add_argument("--mask", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)
branch_of = libs.drop_duplicates("library").set_index("library")["branch"].to_dict()
libraries = sorted(branch_of)
not_used = set()
if a.not_used:
    not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str)["library"])
collected = pd.read_csv(a.reads_table, sep="\t", keep_default_na=False, dtype={"library": str}).set_index("library")

# ------------------------------------------------------------------ names, length, GC
names = pd.read_csv(a.names, sep="\t", header=None, names=["contig", "megahit_name", "flag", "kmer_depth", "length_bp"],
                    dtype={"contig": str, "megahit_name": str})
stats = pd.read_csv(a.stats, sep="\t", header=None, names=["contig", "length_bp", "gc_pct"], dtype={"contig": str})
if list(names.contig) != list(stats.contig) or not (names.length_bp.to_numpy() == stats.length_bp.to_numpy()).all():
    raise SystemExit("the names table and the statistics do not list the same contigs")
T = pd.DataFrame(dict(contig=names.contig, megahit_name=names.megahit_name,
                      circular=np.where(names.flag == 3, "yes", "no"), kmer_depth=names.kmer_depth,
                      length_bp=names.length_bp, gc_pct=stats.gc_pct))
index_of = {c: i for i, c in enumerate(T.contig)}
n = len(T)
length = T.length_bp.to_numpy()


def union_bp(table, start="start", end="end"):
    """Per contig, the bases covered by at least one interval [start, end) of the table, and the merged intervals."""
    bp = np.zeros(n, dtype=np.int64)
    merged = []
    for contig, g in table.groupby("contig", sort=False):
        s, e = g[start].to_numpy(), g[end].to_numpy()
        order = np.argsort(s, kind="stable")
        s, e = s[order], e[order]
        cur_s, cur_e, total = s[0], e[0], 0
        for b, t in zip(s[1:], e[1:]):
            if b <= cur_e:
                cur_e = max(cur_e, t)
            else:
                merged.append((contig, cur_s, cur_e))
                total += cur_e - cur_s
                cur_s, cur_e = b, t
        merged.append((contig, cur_s, cur_e))
        bp[index_of[contig]] = total + cur_e - cur_s
    return bp, merged


# ------------------------------------------------------------------ low complexity, rRNA genes
dust = pd.read_csv(a.dust, sep="\t", header=None, names=["contig", "start", "last"], dtype={"contig": str})
dust["end"] = dust["last"] + 1
dust_bp, _ = union_bp(dust)
T["low_complexity_pct"] = 100 * dust_bp / length

genes = {}
for path in a.rrna:
    models = re.search(r"barrnap_([a-z]+)\.gff$", path).group(1)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            name = re.search(r"Name=([^;]+)", f[8]).group(1).replace("_rRNA", "")
            genes.setdefault(f[0], {}).setdefault(models, set()).add(name)
T["rrna_genes"] = [";".join(f"{m}:{','.join(sorted(g))}" for m, g in sorted(genes[c].items())) if c in genes else ""
                   for c in T.contig]

# ------------------------------------------------------------------ reads mapped back
kinds = ["neither", "one_unmapped", "one_mapped"]
reads = {k: np.zeros(n, dtype=np.int64) for k in kinds}
bases = {k: np.zeros(n, dtype=np.int64) for k in kinds}
per_library = np.zeros((n, len(libraries)), dtype=np.int32)       # kinds neither and one_unmapped
back_reads = {}                                                   # library -> kind -> reads on contigs
for j, lib in enumerate(libraries):
    c = pd.read_csv(os.path.join(a.back_dir, f"{lib}.counts.tsv.gz"), sep="\t", header=None,
                    names=["contig", "kind", "reads", "bases"], dtype={"contig": str})
    c = c[c.contig != "*"]
    idx = c.contig.map(index_of).to_numpy()
    back_reads[lib] = {}
    for k in kinds:
        m = (c.kind == k).to_numpy()
        np.add.at(reads[k], idx[m], c.reads.to_numpy()[m])
        np.add.at(bases[k], idx[m], c.bases.to_numpy()[m])
        back_reads[lib][k] = (idx[m], c.reads.to_numpy()[m])
        if k != "one_mapped":
            np.add.at(per_library[:, j], idx[m], c.reads.to_numpy()[m])
for k in kinds:
    T[f"reads_{k}"] = reads[k]
own = per_library.sum(axis=1)
T["depth"] = (bases["neither"] + bases["one_unmapped"]) / length
all_reads = own + reads["one_mapped"]
T["mapped_end_pct"] = np.where(all_reads > 0, 100 * reads["one_mapped"] / np.maximum(all_reads, 1), np.nan)
T["libraries"] = (per_library > 0).sum(axis=1)
top = per_library.argmax(axis=1)
T["top_library"] = np.where(own > 0, np.array(libraries)[top], "")
T["top_library_pct"] = np.where(own > 0, 100 * per_library.max(axis=1) / np.maximum(own, 1), np.nan)
branches = sorted({branch_of[l] for l in libraries if l not in not_used})
per_branch = np.zeros((n, len(branches)), dtype=np.int64)
for j, lib in enumerate(libraries):
    if lib not in not_used:
        per_branch[:, branches.index(branch_of[lib])] += per_library[:, j]
in_use = per_branch.sum(axis=1)
T["branches"] = (per_branch > 0).sum(axis=1)
T["top_branch"] = np.where(in_use > 0, np.array(branches)[per_branch.argmax(axis=1)], "")
T["top_branch_pct"] = np.where(in_use > 0, 100 * per_branch.max(axis=1) / np.maximum(in_use, 1), np.nan)

# ------------------------------------------------------------------ where the mates of one_unmapped reads sit
anchors = pd.concat([pd.read_csv(os.path.join(a.back_dir, f"{lib}.anchors.tsv.gz"), sep="\t", header=None,
                                 names=["contig", "seq", "start", "reads"], dtype={"contig": str, "seq": str})
                     for lib in libraries], ignore_index=True)
anchors = anchors[anchors.contig != "*"]
anchors = anchors.groupby(["contig", "seq", "start"], sort=False, as_index=False).reads.sum()
total_anchored = anchors.groupby("contig").reads.sum()
best_anchor = anchors.sort_values(["reads", "seq", "start"], ascending=[False, True, True]).drop_duplicates("contig").set_index("contig")
T["anchored_reads"] = T.contig.map(total_anchored).fillna(0).astype(int).to_numpy()
T["anchor"] = [f"{best_anchor.seq[c]}:{best_anchor.start[c]}" if c in best_anchor.index else "" for c in T.contig]
T["anchor_pct"] = [100 * best_anchor.reads[c] / total_anchored[c] if c in best_anchor.index else np.nan for c in T.contig]

# ------------------------------------------------------------------ pieces mapped like reads
P = pd.read_csv(a.pieces, sep="\t", header=None, names=["piece", "flag", "seq", "pos", "mapq", "cigar", "nm", "score"],
                dtype={"piece": str, "seq": str, "cigar": str, "nm": str, "score": str})
parts = P.piece.str.extract(r"^(.*)_sliding:(\d+)-(\d+)$")
if parts[0].isna().any():
    raise SystemExit("a piece name does not look like <contig>_sliding:<start>-<end>")
P["contig"], P["p_start"], P["p_end"] = parts[0], parts[1].astype(int) - 1, parts[2].astype(int)
mapped = (P.flag.to_numpy() & 4) == 0
pieces_n = np.bincount(P.contig.map(index_of).to_numpy(), minlength=n)
pieces_mapped = np.bincount(P.contig[mapped].map(index_of).to_numpy(), minlength=n)
T["pieces"] = pieces_n
T["pieces_mapped_pct"] = 100 * pieces_mapped / np.maximum(pieces_n, 1)

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
rows = []
M = P[mapped]
for contig, p_start, p_end, flag, seq, cigar, nm in zip(M.contig, M.p_start, M.p_end, M.flag, M.seq, M.cigar, M.nm):
    ops = [(int(k), op) for k, op in CIGAR.findall(cigar)]
    aligned = sum(k for k, op in ops if op in "M=XI")
    if aligned < a.piece_min_aligned or int(nm) > a.piece_max_differences / 100 * aligned:
        continue
    lead = ops[0][0] if ops[0][1] in "SH" else 0
    trail = ops[-1][0] if ops[-1][1] in "SH" else 0
    if flag & 16:                                  # the CIGAR reads along the reference: turn it for the piece
        lead, trail = trail, lead
    rows.append((contig, p_start + lead, p_end - trail, seq.split("_", 1)[0]))
copies = pd.DataFrame(rows, columns=["contig", "start", "end", "part"])
copy_bp, merged = union_bp(copies) if len(copies) else (np.zeros(n, dtype=np.int64), [])
T["copy_bp"] = copy_bp
T["copy_pct"] = 100 * copy_bp / length
main_part = copies.groupby("contig").part.agg(lambda x: x.value_counts().index[0]).to_dict() if len(copies) else {}
T["copy_of"] = [main_part.get(c, "") for c in T.contig]
with open(a.mask, "w") as fh:
    order = sorted(merged, key=lambda r: (index_of[r[0]], r[1]))
    for contig, s, e in order:
        fh.write(f"{contig}\t{s}\t{e}\n")

# ------------------------------------------------------------------ the duplicate rule
MAX_DE = a.max_divergence / 100
paf_rows = []
with gzip.open(a.paf, "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        tags = dict(t.split(":", 2)[::2] for t in f[12:])
        if tags.get("tp") != "P" or float(tags["de"]) > MAX_DE:
            continue
        paf_rows.append((f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8]), float(tags["de"]), int(f[10])))
paf = pd.DataFrame(paf_rows, columns=["contig", "qs", "qe", "target", "ts", "te", "de", "columns"])
matched_pct = np.full(n, np.nan)
matched_identity = np.full(n, np.nan)
matched_seq = np.array([""] * n, dtype=object)


def covered(s, e):
    order = np.argsort(s, kind="stable")
    total, cur_s, cur_e = 0, None, None
    for b, t in zip(s[order], e[order]):
        if cur_e is None or b > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = b, t
        else:
            cur_e = max(cur_e, t)
    return total + (cur_e - cur_s if cur_e is not None else 0)


for contig, g in paf.groupby("contig", sort=False):
    i = index_of[contig]
    best = None
    for target, h in g.groupby("target", sort=False):
        m = min(covered(h.qs.to_numpy(), h.qe.to_numpy()), covered(h.ts.to_numpy(), h.te.to_numpy()))
        de = float((h.de * h["columns"]).sum() / h["columns"].sum())
        if best is None or (m, -de) > (best[0], -best[1]):
            best = (m, de, target)
    matched_pct[i] = 100 * best[0] / length[i]
    matched_identity[i] = 100 * (1 - best[1])
    matched_seq[i] = best[2]
T["matched_pct"] = matched_pct
T["matched_identity_pct"] = matched_identity
T["matched_sequence"] = matched_seq

# ------------------------------------------------------------------ the rule for decoys
T["unmasked_bp"] = length - copy_bp
reason = np.array([""] * n, dtype=object)
for name, test in (("short", length < a.min_bp),
                   ("duplicate", np.nan_to_num(matched_pct) >= a.min_matched),
                   ("low_complexity", T.low_complexity_pct.to_numpy() > a.max_low_complexity),
                   ("short_after_masking", T.unmasked_bp.to_numpy() < a.min_bp)):
    reason[(reason == "") & test] = name
T["decoy"] = np.where(reason == "", "yes", "no")
T["left_out_because"] = reason
decoy = (reason == "")

with gzip.open(a.table, "wt") as fh:
    T.to_csv(fh, sep="\t", index=False, float_format="%.2f")
with gzip.open(a.reads_per_library, "wt") as fh:
    pd.DataFrame(per_library, columns=libraries, index=T.contig).to_csv(fh, sep="\t")

# ------------------------------------------------------------------ summary
L = []


def say(text=""):
    L.append(text)


def n50(x):
    x = np.sort(x)[::-1]
    return int(x[np.searchsorted(np.cumsum(x), x.sum() / 2)]) if len(x) else 0


neither_all = 2 * collected.neither_pairs.sum()
one_all = collected.one_pairs.sum()
say(f"Assembly `{a.set}` of the reads that did not map: summary")
say("=" * len(L[0]))
say()
say("1. The contigs")
say(f"   contigs {n:,}; bases {length.sum():,}; longest {length.max():,}; N50 {n50(length):,}; GC {np.average(T.gc_pct, weights=length):.1f}%")
say(f"   marked as a closed circle by MEGAHIT: {(T.circular == 'yes').sum():,}")
say("   by length:            contigs        bases   reads neither   reads one_unmapped   reads one_mapped")
for lo, hi in ((0, 1000), (1000, 2000), (2000, 5000), (5000, 10000), (10000, 10**12)):
    m = (length >= lo) & (length < hi)
    label = f"{lo:,} to {hi - 1:,}" if hi < 10**12 else f"{lo:,} and more"
    say(f"   {label:<18} {m.sum():>10,} {length[m].sum():>12,} {reads['neither'][m].sum():>15,} {reads['one_unmapped'][m].sum():>20,} {reads['one_mapped'][m].sum():>18,}")
say()
say("2. Reads that map back to the contigs, % of the collected reads of that kind (all libraries together)")
say("                                      neither   one_unmapped   one_mapped")
for label, m in (("all contigs", np.ones(n, dtype=bool)), (f"contigs of {a.min_bp:,} bases or more", length >= a.min_bp), ("decoys", decoy)):
    say(f"   {label:<34} {100 * reads['neither'][m].sum() / neither_all:>7.2f} {100 * reads['one_unmapped'][m].sum() / one_all:>14.2f} "
        f"{100 * reads['one_mapped'][m].sum() / one_all:>12.2f}")
say(f"   collected: {neither_all:,} reads of kind neither, {one_all:,} of kind one_unmapped and as many of kind one_mapped")
share = []
for lib in libraries:
    idx, r = back_reads[lib]["neither"]
    got = 2 * collected.neither_pairs[lib]
    share.append((100 * r[decoy[idx]].sum() / got if got else np.nan, lib))
share_values = np.array([s for s, _ in share])
lo, hi = min(share), max(share)
say(f"   per library, reads of kind neither on the decoys, % of its reads of that kind: median {np.nanmedian(share_values):.1f}, "
    f"lowest {lo[0]:.1f} ({lo[1]}), highest {hi[0]:.1f} ({hi[1]})")
unmapped_all = collected.unmapped_reads.sum()
on_decoys = reads["neither"][decoy].sum() + reads["one_unmapped"][decoy].sum()
say(f"   forecast for the next round of mapping: {on_decoys:,} of the {unmapped_all:,} reads that did not map "
    f"({100 * on_decoys / unmapped_all:.1f}%) map to the decoys")
say()
say("3. Copies of reference sequence")
has = copy_bp > 0
say(f"   copy piece: at least {a.piece_min_aligned} bases aligned with no more than {a.piece_max_differences:g}% differences")
say(f"   contigs with a copy stretch: {has.sum():,} of {n:,}; bases in copy stretches: {copy_bp.sum():,} ({100 * copy_bp.sum() / length.sum():.1f}% of all bases)")
say(f"   contigs that are a copy for 90% or more: {(T.copy_pct >= 90).sum():,}; for 10% to 90%: {((T.copy_pct >= 10) & (T.copy_pct < 90)).sum():,}; "
    f"below 10% but some: {(has & (T.copy_pct < 10)).sum():,}")
if len(copies):
    by_part = T[has].groupby("copy_of").agg(contigs=("contig", "size"), copy_bp=("copy_bp", "sum"))
    say("   by the part of the reference that most of a contig's copy pieces map to:")
    for part, r in by_part.sort_values("copy_bp", ascending=False).iterrows():
        say(f"     {part:<8} contigs {int(r.contigs):>8,}   bases in copy stretches {int(r.copy_bp):>12,}")
dup = np.nan_to_num(matched_pct) >= a.min_matched
say(f"   duplicates by the rule for contigs outside the chromosomes (at least {a.min_matched:g}% matched at no more than "
    f"{a.max_divergence:g}% divergence): {dup.sum():,} contigs, {length[dup].sum():,} bases")
say(f"   pieces that map to the reference at all: {pieces_mapped.sum():,} of {pieces_n.sum():,} ({100 * pieces_mapped.sum() / pieces_n.sum():.1f}%)")
say()
say("4. The rule for decoys")
say(f"   decoys: {decoy.sum():,} contigs, {length[decoy].sum():,} bases, of which {copy_bp[decoy].sum():,} are masked as copy stretches "
    f"({T.unmasked_bp[decoy].sum():,} left)")
say(f"   decoys with a masked stretch: {(decoy & has).sum():,}")
for name in ("short", "duplicate", "low_complexity", "short_after_masking"):
    m = reason == name
    say(f"   left out, {name:<20} {m.sum():>9,} contigs {length[m].sum():>13,} bases   reads neither {reads['neither'][m].sum():>10,}")
say("   what other values of --min-bp would give, the other rules unchanged:")
say("     at least     decoys         bases   reads neither on them, % of collected   reads one_unmapped, %")
rest = (np.nan_to_num(matched_pct) < a.min_matched) & (T.low_complexity_pct.to_numpy() <= a.max_low_complexity)
for cut in (500, 1000, 2000, 5000):
    m = rest & (length >= cut) & (T.unmasked_bp.to_numpy() >= cut)
    say(f"     {cut:>8,} {m.sum():>10,} {length[m].sum():>13,} {100 * reads['neither'][m].sum() / neither_all:>23.2f} {100 * reads['one_unmapped'][m].sum() / one_all:>39.2f}")
say()
say("5. The decoys: libraries and branches")
d = T[decoy]
say(f"   decoys with reads from one library only: {(d.libraries == 1).sum():,}; from 2 to 9: {((d.libraries >= 2) & (d.libraries <= 9)).sum():,}; "
    f"from 10 or more: {(d.libraries >= 10).sum():,}; from all {len(libraries)}: {(d.libraries == len(libraries)).sum():,}")
say(f"   decoys of which one library holds 90% or more of the reads: {(d.top_library_pct >= 90).sum():,} "
    f"({d.length_bp[d.top_library_pct >= 90].sum():,} bases)")
say("   bases of decoys by the library with most reads on them (ten largest):")
for lib, bp in d.groupby("top_library").length_bp.sum().sort_values(ascending=False).head(10).items():
    say(f"     {lib:<6} {bp:>12,}")
say(f"   decoys with rRNA genes: {(d.rrna_genes != '').sum():,}")
say(f"   depth of the decoys (reads of all libraries together): median {d.depth.median():.1f}, "
    f"5% {d.depth.quantile(0.05):.1f}, 95% {d.depth.quantile(0.95):.1f}")
say(f"   GC of the decoys: 5% {d.gc_pct.quantile(0.05):.1f}, median {d.gc_pct.median():.1f}, 95% {d.gc_pct.quantile(0.95):.1f}")
say()
say("6. Anchors: contigs whose reads have their mates in the reference")
anch = T[(T.anchored_reads >= 10) & (T.anchor_pct >= 80)]
say(f"   contigs with 10 or more anchored reads of which 80% or more have their mate in one window of 10 kb: {len(anch):,} "
    f"({anch.length_bp.sum():,} bases); of them decoys: {(anch.decoy == 'yes').sum():,}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
