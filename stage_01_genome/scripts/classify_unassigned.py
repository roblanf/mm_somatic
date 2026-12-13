#!/usr/bin/env python
"""Sort the unassigned contigs into groups, and decide which of them join the mapping reference.

Run by stage_01_genome/Snakefile (rule una_classify). Every input is made by that workflow.

Groups, tested in this order:
  copy                one primary alignment to one haplotype covers the contig from its first base to
                      its last, with at most 0.1% divergence (gaps counted once each)
  rdna                at least 10 nuclear rRNA genes (barrnap, partial genes included)
  telomere            at least half of its 10 kb windows hold 100 or more copies of the telomere repeat
  copy_lower_quality  at least 95% of its length is covered by primary alignments to one haplotype
                      with at most 1% divergence
  other_organism      under 1% of its length aligns to the decipiens-like haplotype, under 1% to the
                      virginea-like haplotype and under 1% to the organelles, and under 5% of its
                      21-mers occur in the assembly
  unclassified        anything else

Copies stay out of the reference: with them in, the reads of that stretch of chromosome would have
two equally good targets. Every other group goes in.

Writes the table of all contigs, and for each haplotype a BED file of the chromosome on each side of
every clean copy, over the copy's own length. These flanks are the controls of the read screen. The
BED files use the sequence names of the haplotype's own file, without the prefix of the reference.

Columns of the table that need a word:
  sequence, start, end    the stretch of the haplotype that a copy matches. `sequence` is the name in
                          the haplotype's own file and `reference_name` the name in the mapping
                          reference (with the haplotype's prefix). `start` and `end` are as in a BED
                          file: start counted from 0, end not included. So the first base of the
                          stretch is base start + 1.
  identity_pct            100 x (1 - divergence) of the alignments that define the copy. Divergence is
                          minimap2's `de`: mismatches and gaps over alignment columns, each gap
                          counted once whatever its length.
  insertions, deletions   bases that the contig has and the chromosome lacks (insertions), or the
                          reverse (deletions): number of events, their total and the largest.
  aligned_*_pct           share of the contig covered by any alignment (primary or not) to that
                          target; main_sequence_* is the target sequence that covers most of it.
  aligned_other_contigs_pct  the same for alignments to the other unassigned contigs.
  other_haplotype_*       for a copy: share of the contig covered by primary alignments to the other
                          haplotype, and their identity (as identity_pct, weighted by length).
  rrna_genes              genes found by barrnap's nuclear model, partial ones included, with the
                          count per kind and the median distance between consecutive 18S genes.
  mito_rrna_genes         complete genes found by barrnap's mitochondrial model. Its partial matches
                          are in mito_rrna_partial: nuclear rDNA gives many of those (weak matches of
                          the 18S gene to the 12S model), so they do not show a mitochondrion.
  telomere_windows        10 kb windows with 100 or more copies of the repeat, of windows_10kb.
  nanopore_adapter_ends   ends of the contig (0, 1 or 2) with the adapter within 150 bases.
"""
import argparse
import collections
import re

import pandas as pd

COPY_MAX_DIVERGENCE = 0.001
LOWER_QUALITY_MAX_DIVERGENCE = 0.01
LOWER_QUALITY_MIN_COVERED = 95.0     # percent of the contig
RDNA_MIN_GENES = 10
TELOMERE_MIN_COPIES = 100            # per window; the threshold used in notes/mm_genome_summary.md
TELOMERE_MIN_WINDOWS = 0.5           # share of the contig's windows
ABSENT_MAX_ALIGNED = 1.0             # percent of the contig
ABSENT_MAX_KMERS = 5.0               # percent of the contig's 21-mers
ADAPTER_END = 150                    # bases from a contig end
MIN_FLANK = 20000                    # shortest flank kept as a control

ap = argparse.ArgumentParser()
ap.add_argument("--stats", required=True, help="seqkit fx2tab -n -i -l -g -C N")
ap.add_argument("--adapter", required=True, help="seqkit locate of the Nanopore adapter end")
ap.add_argument("--paf-dec", required=True)
ap.add_argument("--paf-vir", required=True)
ap.add_argument("--paf-org", required=True)
ap.add_argument("--paf-self", required=True)
ap.add_argument("--kmers", required=True, help="mash screen of the contig sketches against the assembly")
ap.add_argument("--rrna", required=True, help="barrnap --kingdom euk")
ap.add_argument("--rrna-mito", required=True, help="barrnap --kingdom mito")
ap.add_argument("--telomere", required=True, help="tidk search windows")
ap.add_argument("--table", required=True)
ap.add_argument("--flanks-dec", required=True)
ap.add_argument("--flanks-vir", required=True)
a = ap.parse_args()


def read_paf(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tags = {t[:2]: t[5:] for t in f[12:]}
            rows.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), t=f[5], tlen=int(f[6]),
                             ts=int(f[7]), te=int(f[8]), primary=tags.get("tp") == "P",
                             de=float(tags["de"]), cg=tags.get("cg", "")))
    cols = ["q", "qlen", "qs", "qe", "t", "tlen", "ts", "te", "primary", "de", "cg"]
    return pd.DataFrame(rows, columns=cols)


def covered(df):
    """Bases of the contig covered by at least one of these alignments."""
    total, end = 0, -1
    for s, e in sorted(zip(df.qs, df.qe)):
        if e > end:
            total += e - max(s, end)
            end = e
    return total


def cigar_counts(cg):
    n, largest = collections.Counter(), collections.Counter()
    for length, op in re.findall(r"(\d+)([=XID])", cg):
        n[op + "_bp"] += int(length)
        n[op] += 1
        largest[op] = max(largest[op], int(length))
    return dict(mismatches=n["X_bp"], insertions=n["I"], insertion_bp=n["I_bp"], largest_insertion_bp=largest["I"],
                deletions=n["D"], deletion_bp=n["D_bp"], largest_deletion_bp=largest["D"])


def main_sequence(df, length):
    """The target sequence that covers most of the contig, and the share of the contig it covers."""
    if df.empty:
        return None, None
    cover = {t: covered(g) for t, g in df.groupby("t")}
    best = max(sorted(cover), key=cover.get)
    return best, round(cover[best] / length * 100, 1)


stats = pd.read_csv(a.stats, sep="\t", header=None, names=["contig", "length_bp", "gc_pct", "n_bp"]).set_index("contig")
paf = {"dec": read_paf(a.paf_dec), "vir": read_paf(a.paf_vir)}
org = read_paf(a.paf_org)
self_ = read_paf(a.paf_self)
self_ = self_[self_.q != self_.t]     # without matches between two places of one contig
# minimap2 -X writes each pair of contigs once, so a contig's matches are the rows where it is the
# query (its own stretch is qs-qe) and the rows where it is the target (its own stretch is ts-te)
as_query = self_[["q", "qs", "qe"]].rename(columns={"q": "contig"})
as_target = self_[["t", "ts", "te"]].rename(columns={"t": "contig", "ts": "qs", "te": "qe"})
self_ = pd.concat([as_query, as_target], ignore_index=True)

kmers = pd.read_csv(a.kmers, sep="\t", header=None, usecols=[1, 4], names=["shared", "contig"]).set_index("contig")
kmers = kmers.shared.str.split("/", expand=True).astype(int)
kmers_pct = kmers[0] / kmers[1] * 100


def read_genes(path):
    """barrnap GFF as a table: contig, start (1-based), kind of gene (e.g. 18S), partial or not."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                kind = re.search(r"Name=([^;]+)", f[8]).group(1).replace("_rRNA", "").replace("_", ".")
                rows.append(dict(contig=f[0], start=int(f[3]), kind=kind, partial="partial" in f[8]))
    return pd.DataFrame(rows, columns=["contig", "start", "kind", "partial"])


genes, genes_mito = read_genes(a.rrna), read_genes(a.rrna_mito)
rrna = collections.Counter(genes.contig)
rrna_mito = collections.Counter(genes_mito.contig[~genes_mito.partial])
rrna_mito_partial = collections.Counter(genes_mito.contig[genes_mito.partial])

tel = pd.read_csv(a.telomere, sep="\t")
tel.columns = ["contig", "window", "forward", "reverse", "repeat"]
tel["full"] = (tel.forward >= TELOMERE_MIN_COPIES) | (tel.reverse >= TELOMERE_MIN_COPIES)
tel = tel.groupby("contig").full.agg(["sum", "size"])

adapter = pd.read_csv(a.adapter, sep="\t")
adapter_ends = collections.defaultdict(set)
for _, r in adapter.iterrows():
    if r["start"] <= ADAPTER_END:
        adapter_ends[r["seqID"]].add("start")
    if r["end"] > stats.loc[r["seqID"], "length_bp"] - ADAPTER_END:
        adapter_ends[r["seqID"]].add("end")

rows, flanks = [], {"dec": [], "vir": []}
for contig, s in stats.iterrows():
    length = int(s.length_bp)
    row = dict(contig=contig, length_bp=length, gc_pct=round(s.gc_pct, 2), n_bp=int(s.n_bp))
    al = {h: paf[h][paf[h].q == contig] for h in paf}
    aligned = {h: covered(al[h]) / length * 100 for h in paf}
    close = {h: al[h][al[h].primary & (al[h].de <= LOWER_QUALITY_MAX_DIVERGENCE)] for h in paf}
    covered_close = {h: covered(close[h]) / length * 100 for h in paf}
    identity, aligned_primary = {}, {}
    for h in paf:
        p = al[h][al[h].primary]
        w = p.qe - p.qs
        identity[h] = 100 * (1 - (p.de * w).sum() / w.sum()) if len(p) else float("nan")
        aligned_primary[h] = covered(p) / length * 100
    aligned_org = covered(org[org.q == contig]) / length * 100
    k = float(kmers_pct.get(contig, 0.0))
    windows_full, windows = (tel.loc[contig, "sum"], tel.loc[contig, "size"]) if contig in tel.index else (0, 1)

    # one alignment from the first base to the last, nearly identical
    whole = []
    for h in paf:
        w = al[h][al[h].primary & (al[h].qs == 0) & (al[h].qe == length) & (al[h].de <= COPY_MAX_DIVERGENCE)]
        whole += [(r.de, h, r) for r in w.itertuples()]
    whole.sort(key=lambda x: x[0])

    hap = None
    if whole:
        group, (_, hap, r) = "copy", whole[0]
        row.update(haplotype=hap, sequence=r.t, start=r.ts, end=r.te, identity_pct=round(100 * (1 - r.de), 2),
                   **cigar_counts(r.cg))
        for side, s0, e0 in (("left", max(0, r.ts - length), r.ts), ("right", r.te, min(r.tlen, r.te + length))):
            if e0 - s0 >= MIN_FLANK:
                flanks[hap].append((r.t, s0, e0, f"{contig}_{side}"))
    elif rrna[contig] >= RDNA_MIN_GENES:
        group = "rdna"
    elif windows_full / windows >= TELOMERE_MIN_WINDOWS:
        group = "telomere"
    elif max(covered_close.values()) >= LOWER_QUALITY_MIN_COVERED:
        group = "copy_lower_quality"
        hap = max(covered_close, key=covered_close.get)
        c = close[hap]
        best = c.assign(w=c.qe - c.qs).groupby("t").w.sum().idxmax()
        c = c[c.t == best]
        w = c.qe - c.qs
        row.update(haplotype=hap, sequence=best, start=c.ts.min(), end=c.te.max(),
                   identity_pct=round(100 * (1 - (c.de * w).sum() / w.sum()), 2))
    elif max(aligned["dec"], aligned["vir"], aligned_org) < ABSENT_MAX_ALIGNED and k < ABSENT_MAX_KMERS:
        group = "other_organism"
    else:
        group = "unclassified"

    other = {"dec": "vir", "vir": "dec"}.get(hap)
    main = {h: main_sequence(al[h], length) for h in paf}
    g = genes[genes.contig == contig]
    starts_18s = sorted(g.start[g.kind == "18S"])
    row.update(
        group=group,
        in_reference="no" if group.startswith("copy") else "yes",
        reference_name=f"{hap}_{row['sequence']}" if hap else None,
        kmers_in_assembly_pct=round(k, 1),
        aligned_dec_pct=round(aligned["dec"], 1),
        main_sequence_dec=main["dec"][0],
        main_sequence_dec_pct=main["dec"][1],
        aligned_vir_pct=round(aligned["vir"], 1),
        main_sequence_vir=main["vir"][0],
        main_sequence_vir_pct=main["vir"][1],
        aligned_organelles_pct=round(aligned_org, 1),
        aligned_other_contigs_pct=round(covered(self_[self_.contig == contig]) / length * 100, 1),
        other_haplotype_aligned_pct=round(aligned_primary[other], 1) if other else None,
        other_haplotype_identity_pct=round(identity[other], 2) if other else None,
        rrna_genes=rrna[contig],
        rrna_genes_by_type=", ".join(f"{kind} {n}" for kind, n in sorted(collections.Counter(g.kind).items())) or None,
        rrna_unit_spacing_bp=int(pd.Series(starts_18s).diff().median()) if len(starts_18s) >= 3 else None,
        mito_rrna_genes=rrna_mito[contig],
        mito_rrna_partial=rrna_mito_partial[contig],
        telomere_windows=int(windows_full),
        windows_10kb=int(windows) if contig in tel.index else None,
        nanopore_adapter_ends=len(adapter_ends[contig]),
    )
    rows.append(row)

columns = ["contig", "length_bp", "gc_pct", "n_bp", "group", "in_reference", "haplotype", "sequence", "reference_name",
           "start", "end", "identity_pct", "mismatches", "insertions", "insertion_bp", "largest_insertion_bp",
           "deletions", "deletion_bp", "largest_deletion_bp", "kmers_in_assembly_pct",
           "aligned_dec_pct", "main_sequence_dec", "main_sequence_dec_pct",
           "aligned_vir_pct", "main_sequence_vir", "main_sequence_vir_pct",
           "aligned_organelles_pct", "aligned_other_contigs_pct",
           "other_haplotype_aligned_pct", "other_haplotype_identity_pct",
           "rrna_genes", "rrna_genes_by_type", "rrna_unit_spacing_bp", "mito_rrna_genes", "mito_rrna_partial",
           "telomere_windows", "windows_10kb", "nanopore_adapter_ends"]
table = pd.DataFrame(rows)
assert set(table.columns) <= set(columns), set(table.columns) - set(columns)
table = table.reindex(columns=columns)
for c in ["start", "end", "mismatches", "insertions", "insertion_bp", "largest_insertion_bp", "deletions",
          "deletion_bp", "largest_deletion_bp", "rrna_unit_spacing_bp", "windows_10kb"]:
    table[c] = table[c].astype("Int64")
order = ["copy", "copy_lower_quality", "rdna", "telomere", "other_organism", "unclassified"]
table["_o"] = table.group.map(order.index)
table = table.sort_values(["_o", "contig"]).drop(columns="_o")
table.to_csv(a.table, sep="\t", index=False, na_rep="")

for hap, path in (("dec", a.flanks_dec), ("vir", a.flanks_vir)):
    with open(path, "w") as fh:
        for f in flanks[hap]:
            fh.write("\t".join(map(str, f)) + "\n")
