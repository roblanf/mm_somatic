#!/usr/bin/env python
"""Summarise the BLAST searches of the other-organism contigs: which sequences and organisms they match.

Run by stage_01_genome/Snakefile (rule una_blast_summary). Each input file is the tabular output of
one search, named other_organism_vs_<database>.<task>.tsv. Its columns are those of the workflow's
BLAST_COLUMNS, passed here as --columns so that the list is kept in one place.

How the alignments of one contig are added up per database sequence (subject), and how the subjects
are ranked, is in blast_tools.py. In the table, contig_bp_matched and contig_matched_pct are the bases
and the share of the contig covered by at least one alignment to the subject. class, order and family
of the subject's organism come from NCBI's taxonomy (--lineage, written by TaxonKit); "-" where the
taxonomy gives the organism none.

Writes, in the output folder:
  other_organism_blast.tsv           the ten best subjects for each contig in each search
  other_organism_blast_summary.txt   per search: how much of each contig is matched and by what
"""
import argparse
import collections
from pathlib import Path

import pandas as pd

from blast_tools import columns_of, covered, first_taxid, read_hits, read_lineage, subjects

TOP = 10

ap = argparse.ArgumentParser()
ap.add_argument("--table", required=True)
ap.add_argument("--searches", required=True, nargs="+")
ap.add_argument("--databases", required=True, help="databases.txt written by rule blast_db")
ap.add_argument("--columns", required=True, help="the -outfmt string of the searches, e.g. '6 qseqid sacc ...'")
ap.add_argument("--lineage", required=True, help="taxid, class, order, family, genus, species (rule una_blast_lineage)")
ap.add_argument("--out-dir", required=True)
a = ap.parse_args()
out_dir = Path(a.out_dir)
out_dir.mkdir(parents=True, exist_ok=True)
COLUMNS = columns_of(a.columns)

t = pd.read_csv(a.table, sep="\t").set_index("contig")
contigs = t.index[t.group == "other_organism"]
lineage = read_lineage(a.lineage)
RANKS = ["class", "order", "family"]


def counts(values):
    return ", ".join(f"{k} {n}" for k, n in collections.Counter(values).most_common()) or "none"


rows, L = [], []
say = L.append
say("BLAST of the other-organism contigs: summary")
say("============================================")
say("Databases (from databases.txt):")
for line in Path(a.databases).read_text().splitlines():
    if line.startswith("Database:") or "sequences;" in line or line.startswith("Date:"):
        say("  " + line.strip().split("\t")[0])
for f in a.searches:
    search = Path(f).name[len("other_organism_vs_"):-len(".tsv")]
    hits = read_hits(f, COLUMNS)
    hits["family"] = hits.taxid.map(first_taxid).map(lineage.family).fillna("-")
    say("")
    say(f"Search: {search}  ({len(hits):,} alignments)")
    best = []
    for c in contigs:
        h = hits[hits["query"] == c]
        length = t.loc[c, "length_bp"]
        if h.empty:
            say(f"  {c} ({length:,} bp): no match")
            continue
        per = subjects(h, length).rename(columns={"matched_bp": "contig_bp_matched", "matched_pct": "contig_matched_pct"})
        per.insert(0, "contig", c)
        per.insert(0, "search", search)
        for rank in RANKS:
            per[rank] = per.taxid.map(lineage[rank]).fillna("-")
        rows.append(per.head(TOP))
        b = per.iloc[0]
        best.append(b)
        say(f"  {c} ({length:,} bp): {covered(h, length) / length * 100:.1f}% of the contig matched by any subject; "
            f"{len(per)} subjects")
        say(f"      best: {b.organism} ({b.accession}; {b.family}), {b.contig_matched_pct}% of the contig at "
            f"{b.identity_pct}% identity")
        say(f"      the best {min(TOP, len(per))} by group: {counts(per.head(TOP).organism_group)}; "
            f"by family: {counts(per.head(TOP).family)}")
    total = t.loc[contigs, "length_bp"].sum()
    bp = sum(covered(h, t.loc[c, "length_bp"]) for c, h in hits.groupby("query"))
    say(f"  all contigs together: {bp:,} of {total:,} bp matched by any subject ({bp / total * 100:.1f}%)")
    if len(hits):
        say("  alignments by organism group: " + counts(hits.organism_group))
        long, high = hits[hits.length >= 1000], hits[hits.identity >= 95]
        say(f"  alignments of 1,000 bp or more: {len(long):,}" + (f"; highest identity {long.identity.max():.1f}%" if len(long) else ""))
        say(f"  alignments at 95% identity or more: {len(high):,}" + (f"; longest {high.length.max():,} bp" if len(high) else ""))
    if best:
        say(f"  identity to the best subject of a contig: {min(b.identity_pct for b in best)} to "
            f"{max(b.identity_pct for b in best)}%; share of the contig that it matches: "
            f"{min(b.contig_matched_pct for b in best)} to {max(b.contig_matched_pct for b in best)}%")
    say("  best subject of each contig, by group: " + counts(b.organism_group for b in best))
    say("  best subject of each contig, by class: " + counts(b["class"] for b in best))
    say("  best subject of each contig, by order: " + counts(b.order for b in best))
    say("  best subject of each contig, by family: " + counts(b.family for b in best))
    # all alignments of the search by family of the subject: how much of the contigs they cover, and how alike they are
    fam = []
    for family, h in hits.groupby("family"):
        bp = sum(covered(x, t.loc[c, "length_bp"]) for c, x in h.groupby("query"))
        fam.append((family, h.accession.nunique(), h["query"].nunique(), bp, (h.identity * h.length).sum() / h.length.sum()))
    if fam:
        say("  all subjects by family (subjects, contigs matched, contig bases covered, identity of the alignments):")
        for family, n, nc, bp, ident in sorted(fam, key=lambda x: -x[3])[:10]:
            say(f"      {family:<24}{n:>5}{nc:>4}{bp:>10,}{ident:>8.1f}%")

cols = ["search", "contig", "rank", "accession", "organism", "taxid", "organism_group", "kingdom", "class", "order",
        "family", "contig_bp_matched", "contig_matched_pct", "identical_bp", "identity_pct", "bitscore_best", "title"]
(pd.concat(rows)[cols] if rows else pd.DataFrame(columns=cols)).to_csv(out_dir / "other_organism_blast.tsv", sep="\t",
                                                                        index=False, quoting=3)
(out_dir / "other_organism_blast_summary.txt").write_text("\n".join(L) + "\n")
