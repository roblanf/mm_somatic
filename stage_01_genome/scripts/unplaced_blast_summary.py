#!/usr/bin/env python
"""Summarise the BLAST search of contigs that are not in a chromosome: is any of them not plant?

Run by stage_01_genome/Snakefile (rules unplaced_blast_summary and unassigned_blast_summary); needs
blast_tools.py beside it. The contigs are the unplaced contigs (the sequences of the two haplotype
files that are not chromosomes) or the unassigned contigs (the assembly's third file), or both sets
together: every input can be several files. Each contig was cut into windows and each window was
searched on its own, so that every stretch of a contig gets its own list of best database sequences
(subjects). Contig names carry a prefix as in the mapping reference: dec_ or vir_ for the haplotype
file that a contig is in, una_ for an unassigned contig (haplotype "unassigned"). name_in_assembly
is the name without it.

There can be a second, more sensitive search (--hits-second) of the windows that the first search
left without any alignment. A window's numbers come from the search that found it (found_by).

How the alignments of one window are added up per subject is in blast_tools.py. The plant groups are
BLAST's organism groups that count as plant (--plant-groups). A subject that stands for several
organisms is plant only if all its groups are.

For each window:
  gc_pct              GC content
  found_by            the search that its alignments come from; empty if neither search found any
  matched_bp          bases covered by at least one alignment
  plant_bp            bases covered by an alignment to a plant
  not_plant_bp        bases covered only by alignments to organisms that are not plants: sequence that
                      matches something in the database, but no plant
  chloroplast_bp, mitochondrion_bp, rrna_bp
                      bases covered by an alignment to a subject whose title says that it is chloroplast
                      DNA, mitochondrial DNA, or rRNA genes or their spacers (the rules are in KINDS below;
                      each subject gets the first kind that fits). Titles of mRNA and of predicted genes
                      are left out, because many nuclear genes are named after the organelle that their
                      protein goes to or after the rRNA that it works on. The rules are rough: they are
                      for finding contigs that are mostly organelle or rDNA sequence, not for exact shares
  best_*              the subject with most identical bases
  not_plant_*         the same among the subjects that are not plants
  kmers_in_chromosomes_pct
                      only with --kmers, and only for a window without any alignment: the share of its
                      sampled 21-mers that occur somewhere in the chromosomes of the assembly (Mash
                      screen). Sequence of another organism shares almost none. Empty for a window
                      that has no 21-mers: one shorter than 21 bases, or one made of N
For each contig, the sums over its windows, and:
  group, copy_of, copy_identity_pct
                      only with --groups, and only for the unassigned contigs: what stage 1 found
                      (unassigned_contigs.tsv). group is copy, copy_lower_quality, rdna, telomere or
                      other_organism; a copy matches the stretch copy_of of the reference (1-based,
                      both ends included) at copy_identity_pct
  gc_window_min, gc_window_max   lowest and highest GC content among its full-length windows
                      (windows made of N are left out)
  windows_<search>    windows with an alignment in the first search, and windows with one only in the second
  windows_plant       windows with at least one alignment to a plant, in either search
  windows_no_match    windows without any alignment in either search
  longest_no_match_bp longest stretch of the contig made of windows without any alignment
  no_match_kmers_in_chromosomes_pct_min, _median
                      only with --kmers: lowest and median kmers_in_chromosomes_pct of its windows
                      without any alignment
start and end are BED-style (start counts from 0), as in unassigned_contigs.tsv.

A search keeps the 50 best subjects of a window and 20 alignments per subject, so matched_bp is
a lower limit. A window without a match is not thereby foreign: BLAST only finds sequence that
is similar to something in the database.

Writes, in the output folder (--prefix, here unplaced_blast, is the start of the names):
  unplaced_blast.tsv           one row per contig
  unplaced_blast_windows.tsv   one row per window
  unplaced_blast_summary.txt   the numbers used in README.md
"""
import argparse
import collections
import re
from pathlib import Path

import pandas as pd

from blast_tools import columns_of, mask, read_hits, subjects

# kind of a subject, from its title: (name, title must match, title must not match). The first that fits is used.
NOT_GENOMIC = r"PREDICTED|mRNA|cDNA|misc_RNA|ncRNA|transcript|nuclear|precursor"
KINDS = [("chloroplast", r"\b(chloroplast|plastid|plastome)\b", NOT_GENOMIC),
         ("mitochondrion", r"\b(mitochondrion|mitochondrial|mitochondria)\b", NOT_GENOMIC),
         ("rrna", r"ribosomal RNA|\brRNA\b|\brDNA\b|transcribed spacer|intergenic spacer",
          r"mRNA|cDNA|misc_RNA|protein|transferase|synthase|helicase|processing|biogenesis")]
KINDS = [(name, re.compile(yes, re.I), re.compile(no, re.I)) for name, yes, no in KINDS]

ap = argparse.ArgumentParser()
ap.add_argument("--contigs", required=True, nargs="+", help="the contigs: seqkit fx2tab -n -i -l -g -C N (one file or several)")
ap.add_argument("--windows", required=True, nargs="+", help="their windows: seqkit fx2tab -n -i -l -g")
ap.add_argument("--hits", required=True, nargs="+", help="tabular output of the search, one query per window")
ap.add_argument("--columns", required=True, help="the -outfmt string of the search, e.g. '6 qseqid sacc ...'")
ap.add_argument("--search", required=True, help="label of the search, e.g. core_nt.megablast")
ap.add_argument("--hits-second", nargs="+", help="output of a second search, of the windows that the first left without an alignment")
ap.add_argument("--search-second", help="label of the second search, e.g. core_nt.dc-megablast")
ap.add_argument("--plant-groups", required=True, nargs="+", help="BLAST's organism groups that count as plant")
ap.add_argument("--db-check", help="blast_databases.tsv written by rule blast_db_check, for the version of the database")
ap.add_argument("--kmers", nargs="+", help="mash screen output (one file or several): the sketches of the windows without "
                "any alignment, screened against the chromosomes of the assembly")
ap.add_argument("--sketches", nargs="+", help="mash info -t of those sketches, for the number of k-mers sampled per window; "
                "needed with --kmers")
ap.add_argument("--kmer-length", type=int, default=21, help="k of those sketches, for the text of the summary")
ap.add_argument("--groups", help="unassigned_contigs.tsv of stage 1: adds what is known about each unassigned contig")
ap.add_argument("--prefix", default="unplaced_blast", help="start of the names of the three output files")
ap.add_argument("--title", default="BLAST of the unplaced contigs of the two haplotypes: summary")
ap.add_argument("--out-dir", required=True)
a = ap.parse_args()
out_dir = Path(a.out_dir)
out_dir.mkdir(parents=True, exist_ok=True)
PLANT = set(a.plant_groups)
TOP = 5
HAPLOTYPE = {"dec": "dec", "vir": "vir", "una": "unassigned"}     # from the prefix of a contig's name


def is_plant(group):
    return all(g in PLANT for g in str(group).split(";"))


def kind_of(title):
    for name, yes, no in KINDS:
        if yes.search(title) and not no.search(title):
            return name
    return "other"


def pct(x, total):
    return round(x / total * 100, 1) if total else 0.0


def longest_run(lengths, flags):
    """Most bases in consecutive windows that are flagged."""
    best = run = 0
    for length, flag in zip(lengths, flags):
        run = run + length if flag else 0
        best = max(best, run)
    return best


def read_all(paths, names):
    return pd.concat([pd.read_csv(p, sep="\t", header=None, names=names) for p in paths], ignore_index=True)


contigs = read_all(a.contigs, ["contig", "length_bp", "gc_pct", "n_bp"]).set_index("contig")
if contigs.index.has_duplicates:
    raise SystemExit("a contig name is there more than once")
prefixes = contigs.index.str.split("_").str[0]
if not set(prefixes) <= set(HAPLOTYPE):
    raise SystemExit(f"contig names must start with one of {', '.join(p + '_' for p in HAPLOTYPE)}")
contigs.insert(0, "haplotype", prefixes.map(HAPLOTYPE))
win = read_all(a.windows, ["window", "length_bp", "gc_pct"])
parts = win.window.str.extract(r"^(.*)_sliding:(\d+)-(\d+)$")
if parts.isna().any().any():
    raise SystemExit("a window name does not look like <contig>_sliding:<start>-<end>")
win["contig"], win["start"], win["end"] = parts[0], parts[1].astype(int) - 1, parts[2].astype(int)
if set(win.contig) != set(contigs.index) or not win.groupby("contig").length_bp.sum().equals(contigs.length_bp.sort_index()):
    raise SystemExit("the windows do not add up to the contigs")
WINDOW = int(win.length_bp.max())

SEARCHES = [a.search.split(".", 1)[1]]                         # the name of a search is its task, e.g. megablast
hits = pd.concat([read_hits(p, columns_of(a.columns)) for p in a.hits], ignore_index=True)
hits["found_by"] = SEARCHES[0]
if a.hits_second:
    SEARCHES.append(a.search_second.split(".", 1)[1])
    second = pd.concat([read_hits(p, columns_of(a.columns)) for p in a.hits_second], ignore_index=True)
    if set(second["query"]) & set(hits["query"]):
        raise SystemExit("the second search has a window that the first search had found already")
    second["found_by"] = SEARCHES[1]
    hits = pd.concat([hits, second], ignore_index=True)
unknown = set(hits["query"]) - set(win.window)
if unknown:
    raise SystemExit(f"the search has queries that are not windows, e.g. {sorted(unknown)[0]}")
kinds = {t: kind_of(t) for t in hits.title.unique()}          # each distinct title is looked at once
hits["kind"] = hits.title.map(kinds)
hits["plant"] = hits.organism_group.map({g: is_plant(g) for g in hits.organism_group.unique()})
by_window = dict(tuple(hits.groupby("query")))

known = None                                                  # what stage 1 found about the unassigned contigs
if a.groups:
    known = pd.read_csv(a.groups, sep="\t", dtype=str, keep_default_na=False)
    known.index = "una_" + known.contig
    missing = set(contigs.index[contigs.haplotype == "unassigned"]) - set(known.index)
    if missing:
        raise SystemExit(f"--groups has no row for {sorted(missing)[0]}")

kmers = None                                                  # window -> share of its sketched k-mers found in the chromosomes
if a.kmers:
    if not a.sketches:
        raise SystemExit("--kmers needs --sketches")
    k = read_all(a.kmers, ["identity", "shared", "multiplicity", "p_value", "window", "comment"])
    found = k.shared.str.split("/", expand=True).astype(int)
    kmers = dict(zip(k.window, (found[0] / found[1] * 100).round(1)))
    sk = pd.concat([pd.read_csv(p, sep="\t", comment="#", header=None, usecols=[0, 2], names=["hashes", "window"])
                    for p in a.sketches], ignore_index=True)
    sketched = set(sk.window[sk.hashes > 0])                  # windows that have k-mers
    if (set(kmers) | set(sk.window)) - set(win.window):
        raise SystemExit("--kmers or --sketches has a sketch that is not a window")
    if set(kmers) - sketched:
        raise SystemExit("--kmers has a window that --sketches does not have")

rows, flagged = [], {}
for w in win.itertuples():
    r = dict(contig=w.contig, haplotype=contigs.haplotype[w.contig], start=w.start, end=w.end, length_bp=w.length_bp,
             gc_pct=round(w.gc_pct, 2), found_by="", alignments=0, subjects=0, matched_bp=0, matched_pct=0.0, plant_bp=0,
             not_plant_bp=0,
             chloroplast_bp=0, mitochondrion_bp=0, rrna_bp=0,
             best_accession="", best_organism="", best_group="", best_matched_pct="", best_identity_pct="",
             best_title="", not_plant_accession="", not_plant_organism="", not_plant_group="", not_plant_matched_bp="",
             not_plant_identity_pct="")
    h = by_window.get(w.window)
    if h is not None:
        m_plant, m_other = mask(h[h.plant], w.length_bp), mask(h[~h.plant], w.length_bp)
        per = subjects(h, w.length_bp)
        b = per.iloc[0]
        r.update(found_by=h.found_by.iloc[0], alignments=len(h), subjects=len(per), matched_bp=int((m_plant | m_other).sum()),
                 plant_bp=int(m_plant.sum()), not_plant_bp=int((m_other & ~m_plant).sum()),
                 best_accession=b.accession, best_organism=b.organism, best_group=b.organism_group,
                 best_matched_pct=b.matched_pct, best_identity_pct=b.identity_pct, best_title=b.title)
        for name, _, _ in KINDS:
            r[f"{name}_bp"] = int(mask(h[h.kind == name], w.length_bp).sum())
        r["matched_pct"] = pct(r["matched_bp"], w.length_bp)
        others = per[~per.organism_group.map(is_plant)]
        if len(others):
            o = others.iloc[0]
            r.update(not_plant_accession=o.accession, not_plant_organism=o.organism, not_plant_group=o.organism_group,
                     not_plant_matched_bp=o.matched_bp, not_plant_identity_pct=o.identity_pct)
        if r["not_plant_bp"] or not is_plant(b.organism_group):
            flagged[(w.contig, w.start)] = per.head(TOP)
    if kmers is not None:                                     # a sketch that mash screen does not list shares no k-mer
        r["kmers_in_chromosomes_pct"] = kmers.get(w.window, 0.0) if h is None and w.window in sketched else ""
    rows.append(r)
W = pd.DataFrame(rows)
W.to_csv(out_dir / f"{a.prefix}_windows.tsv", sep="\t", index=False, quoting=3)

crow = []
for c, g in W.groupby("contig", sort=False):
    m = g[g.alignments > 0]
    full = g[(g.length_bp == WINDOW) & g.gc_pct.notna()]        # without windows made of N
    if not len(full):
        full = g
    length = contigs.length_bp[c]
    crow.append(dict(contig=c, haplotype=contigs.haplotype[c], name_in_assembly=c.split("_", 1)[1], length_bp=length,
                     gc_pct=round(contigs.gc_pct[c], 2), gc_window_min=full.gc_pct.min(), gc_window_max=full.gc_pct.max(),
                     windows=len(g), **{"windows_" + k.replace("-", "_"): int((g.found_by == k).sum()) for k in SEARCHES},
                     windows_plant=int((g.plant_bp > 0).sum()), windows_no_match=len(g) - len(m),
                     longest_no_match_bp=longest_run(g.length_bp, g.alignments == 0),
                     alignments=g.alignments.sum(), matched_bp=g.matched_bp.sum(), matched_pct=pct(g.matched_bp.sum(), length),
                     plant_bp=g.plant_bp.sum(), plant_pct=pct(g.plant_bp.sum(), length), not_plant_bp=g.not_plant_bp.sum(),
                     chloroplast_pct=pct(g.chloroplast_bp.sum(), length), mitochondrion_pct=pct(g.mitochondrion_bp.sum(), length),
                     rrna_pct=pct(g.rrna_bp.sum(), length),
                     best_identity_pct_median=round(m.best_identity_pct.astype(float).median(), 1) if len(m) else "",
                     best_groups="; ".join(f"{k} {n}" for k, n in collections.Counter(m.best_group).most_common()),
                     best_organisms="; ".join(f"{k} {n}" for k, n in collections.Counter(m.best_organism).most_common(3))))
    if kmers is not None:
        k = pd.to_numeric(g.kmers_in_chromosomes_pct, errors="coerce").dropna()
        crow[-1].update(no_match_kmers_in_chromosomes_pct_min=k.min() if len(k) else "",
                        no_match_kmers_in_chromosomes_pct_median=round(k.median(), 1) if len(k) else "")
C = pd.DataFrame(crow)
if known is not None:
    k = known.reindex(C.contig).fillna("")
    copy_of = [f"{r.reference_name}:{int(r.start) + 1}-{r.end}" if r.reference_name else "" for r in k.itertuples()]
    C.insert(3, "group", k.group.values)
    C.insert(4, "copy_of", copy_of)
    C.insert(5, "copy_identity_pct", k.identity_pct.values)
C.to_csv(out_dir / f"{a.prefix}.tsv", sep="\t", index=False, quoting=3)

# ------------------------------------------------------------------------------------ summary
L = []
say = L.append
total = contigs.length_bp.sum()
say(a.title)
say("=" * len(a.title))
db = a.search.split(".")[0]
check = pd.read_csv(a.db_check, sep="\t", dtype=str, keep_default_na=False).set_index("database") if a.db_check else None
if check is not None and db in check.index:
    d = check.loc[db]
    say(f"Search: {a.search}. Database {db}: snapshot {d.snapshot}, {int(d.sequences_found):,} sequences, "
        f"{int(d.bases_found):,} bases")
else:
    say(f"Search: {a.search}")
say(f"Organism groups that count as plant (BLAST's names): {', '.join(sorted(PLANT))}")
say("")
say("Contigs")
for hap, g in contigs.groupby("haplotype", sort=False):
    say(f"  {hap}: {len(g)} contigs, {g.length_bp.sum():,} bp (shortest {g.length_bp.min():,}, median "
        f"{int(g.length_bp.median()):,}, longest {g.length_bp.max():,}); GC {g.gc_pct.min():.1f} to {g.gc_pct.max():.1f}%")
say(f"  together: {len(contigs)} contigs, {total:,} bp, {contigs.n_bp.sum():,} N")
full = W[W.length_bp == WINDOW]
say(f"  windows: {len(W)}, of which {len(full)} of {WINDOW:,} bp and {len(W) - len(full)} shorter (the last of each contig; "
    f"shortest {W.length_bp.min():,} bp)")
if full.gc_pct.isna().any():                                  # seqkit gives no GC content for a window made of N
    say(f"  full-length windows made of N (a gap): {full.gc_pct.isna().sum()}; they are left out of the GC numbers")
    full = full[full.gc_pct.notna()]
say(f"  GC content of the full-length windows: lowest {full.gc_pct.min():.1f}%, median {full.gc_pct.median():.1f}%, "
    f"highest {full.gc_pct.max():.1f}%; outside 30 to 50%: {((full.gc_pct < 30) | (full.gc_pct > 50)).sum()}")
say("")
say("Matches")
matched = W[W.alignments > 0]
none = W[W.alignments == 0]
say(f"  alignments: {len(hits):,}, to {hits.accession.nunique():,} database sequences")
say("  alignments by organism group: " + ", ".join(f"{k} {n:,}" for k, n in hits.organism_group.value_counts().items()))
for i, k in enumerate(SEARCHES):
    f = W[W.found_by == k]
    searched = len(W) if i == 0 else len(W) - (W.found_by == SEARCHES[0]).sum()
    say(f"  {k}: {searched} windows searched" + ("" if i == 0 else f" (those that {SEARCHES[0]} left without an alignment)")
        + f"; {len(f)} have at least one alignment; they hold {f.length_bp.sum():,} bp ({pct(f.length_bp.sum(), total)}% of all bases)")
    if len(f):
        say(f"      {(f.alignments).sum():,} alignments; windows at the limit of 50 database sequences: {(f.subjects == 50).sum()}; "
            f"share of a window covered by its alignments: median {f.matched_pct.median():.1f}%")
        say(f"      identity to the best subject: median {f.best_identity_pct.astype(float).median():.1f}%, lowest "
            f"{f.best_identity_pct.astype(float).min():.1f}%, highest {f.best_identity_pct.astype(float).max():.1f}%")
        say("      organism group of the best subject (windows): " + ", ".join(f"{g} {n}" for g, n in f.best_group.value_counts().items()))
plantw = W[W.plant_bp > 0]
say(f"  windows with at least one alignment to a plant: {len(plantw)} of {len(W)}; they hold {plantw.length_bp.sum():,} bp "
    f"({pct(plantw.length_bp.sum(), total)}% of the bases)")
say(f"  windows whose alignments are all to organisms that are not plants: {((W.alignments > 0) & (W.plant_bp == 0)).sum()}")
say(f"  windows without any alignment: {len(none)}; they hold {none.length_bp.sum():,} bp ({pct(none.length_bp.sum(), total)}% of the bases)")
say(f"  contigs with an alignment to a plant in every window: {(C.windows_plant == C.windows).sum()} of {len(C)}; "
    f"in no window: {(C.windows_plant == 0).sum()}")
say(f"  bases covered by an alignment: {W.matched_bp.sum():,} ({pct(W.matched_bp.sum(), total)}%)")
say(f"  bases covered by an alignment to a plant: {W.plant_bp.sum():,} ({pct(W.plant_bp.sum(), total)}%)")
say(f"  bases covered only by alignments to organisms that are not plants: {W.not_plant_bp.sum():,} "
    f"({W.not_plant_bp.sum() / total * 100:.3f}%), in {(W.not_plant_bp > 0).sum()} windows of "
    f"{(C.not_plant_bp > 0).sum()} contigs")
for name, _, _ in KINDS:
    bp = W[f"{name}_bp"].sum()
    say(f"  bases covered by an alignment to {name} sequence: {bp:,} ({pct(bp, total)}%), in "
        f"{(W[f'{name}_bp'] > 0).sum()} windows of {(C[f'{name}_pct'] > 0).sum()} contigs")
say("")
C["set"] = C.haplotype if known is None else [g or h for g, h in zip(C.group, C.haplotype)]
W["set"] = W.contig.map(C.set_index("contig").set)
say("By haplotype" + ("" if known is None else ", and for the unassigned contigs by their group in stage 1"))
say("  A window is 'plant' if the organism group of its best subject is a plant group, 'not plant' if it is another group.")
say(f"  {'':<20}{'contigs':>8}{'bp':>12}{'windows':>9}{'plant':>7}{'not plant':>11}{'no match':>10}{'matched bp':>12}"
    f"{'by a plant':>12}{'only others':>13}")
order = ["dec", "vir", "copy", "copy_lower_quality", "rdna", "telomere", "other_organism"]
sets = sorted(dict.fromkeys(C.set), key=lambda k: order.index(k) if k in order else len(order))
for k in sets:
    c, w = C[C.set == k], W[W.set == k]
    best_plant = w.best_group.map(is_plant) & (w.alignments > 0)
    say(f"  {k:<20}{len(c):>8}{c.length_bp.sum():>12,}{len(w):>9}{best_plant.sum():>7}{((w.alignments > 0) & ~best_plant).sum():>11}"
        f"{(w.alignments == 0).sum():>10}{w.matched_bp.sum():>12,}{w.plant_bp.sum():>12,}{w.not_plant_bp.sum():>13,}")
for k in sets:
    w = W[(W.set == k) & (W.alignments > 0)]
    say(f"  organism group of the best subject, {k} (windows): "
        + (", ".join(f"{g} {n}" for g, n in w.best_group.value_counts().items()) or "none"))
C, W = C.drop(columns="set"), W.drop(columns="set")
say("")
say("Most common organisms of the best subject (windows)")
for k, n in collections.Counter(matched.best_organism).most_common(15):
    say(f"  {k:<44}{n:>6}")
say("")
say("Windows without any alignment")
say(f"  {len(none)} windows, {none.length_bp.sum():,} bp, in {none.contig.nunique()} contigs; of full length: {(none.length_bp == WINDOW).sum()}")
if len(none):
    nf = none[(none.length_bp == WINDOW) & none.gc_pct.notna()]
    if len(nf):
        say(f"  GC content of those of full length: lowest {nf.gc_pct.min():.1f}%, median {nf.gc_pct.median():.1f}%, highest {nf.gc_pct.max():.1f}%")
    say(f"  longest stretch of a contig without any alignment: {C.longest_no_match_bp.max():,} bp "
        f"({C.contig[C.longest_no_match_bp.idxmax()]})")
    edges = [(1, "one window"), (2, "two"), (5, "three to five"), (10**9, "more than five")]
    runs = collections.Counter()
    for c, g in W.groupby("contig", sort=False):
        run = 0
        for flag in list(g.alignments == 0) + [False]:
            if flag:
                run += 1
            elif run:
                runs[next(label for top, label in edges if run <= top)] += 1
                run = 0
    say("  stretches of consecutive windows without any alignment: " + ", ".join(f"{label} {runs[label]}" for _, label in edges))
    if kmers is not None:
        k = pd.to_numeric(none.kmers_in_chromosomes_pct, errors="coerce")
        say(f"  share of a window's sampled {a.kmer_length}-mers that occur in the chromosomes of the assembly ({k.notna().sum()} windows; "
            f"{k.isna().sum()} have no {a.kmer_length}-mers, being shorter than that or made of N):")
        if k.notna().any():
            say(f"      lowest {k.min():.1f}%, median {k.median():.1f}%, highest {k.max():.1f}%; under 5%: {(k < 5).sum()} windows, "
                f"5 to 50%: {((k >= 5) & (k < 50)).sum()}, 50 to 90%: {((k >= 50) & (k < 90)).sum()}, 90% or more: {(k >= 90).sum()}")
            low = none[k < 5]
            say(f"      windows under 5%, which match neither the database nor the chromosomes: {len(low)}"
                + (f", in {low.contig.nunique()} contigs: " + ", ".join(f"{c} {n}" for c, n in low.contig.value_counts().items()) if len(low) else ""))
    if len(none) <= 100:
        for r in none.itertuples():
            say(f"      {r.contig}:{r.start + 1:,}-{r.end:,}  {r.length_bp:,} bp  "
                + ("made of N" if pd.isna(r.gc_pct) else f"GC {r.gc_pct}%")
                + (f"  {a.kmer_length}-mers in the chromosomes {r.kmers_in_chromosomes_pct}%" if kmers is not None and r.kmers_in_chromosomes_pct != "" else ""))
say("")
say("Contigs by the share of their windows that have an alignment to a plant")
share = C.windows_plant / C.windows * 100
bins = [("all", share == 100), ("90% or more", (share >= 90) & (share < 100)), ("50 to 90%", (share >= 50) & (share < 90)),
        ("under 50%", (share > 0) & (share < 50)), ("none", share == 0)]
for label, keep in bins:
    say(f"  {label:<14}{keep.sum():>5} contigs{C.length_bp[keep].sum():>14,} bp")
say("")
say("Contigs that are mostly organelle or rDNA sequence (share of their bases matching such sequence)")
for name, _, _ in KINDS:
    col = f"{name}_pct"
    top = C[C[col] >= 20].sort_values(col, ascending=False)
    say(f"  {name}: {len(top)} contigs at 20% or more" + (":" if len(top) else ""))
    for r in top.itertuples():
        say(f"      {r.contig}  {r.length_bp:,} bp  GC {r.gc_pct}%  {getattr(r, col)}%")
say("")
nomatch = C[C.windows_no_match == C.windows]
say(f"Contigs without any alignment: {len(nomatch)}")
for r in nomatch.itertuples():
    say(f"  {r.contig}  {r.length_bp:,} bp  GC {r.gc_pct}%")
say("")
only = W[W.not_plant_bp > 0]
say("Bases covered only by organisms that are not plants, by the group of the window's best subject that is not a plant "
    "(windows, bases)")
for k, r in only.groupby("not_plant_group").not_plant_bp.agg(["size", "sum"]).sort_values("sum", ascending=False).iterrows():
    say(f"  {k:<28}{r['size']:>6}{r['sum']:>14,}")
say("")
say(f"Windows to look at: best subject not a plant, or bases covered only by organisms that are not plants: {len(flagged)}")
for (c, start), per in flagged.items():
    w = W[(W.contig == c) & (W.start == start)].iloc[0]
    say(f"  {c}:{start + 1:,}-{w.end:,} ({w.length_bp:,} bp, GC {w.gc_pct}%): {w.matched_bp:,} bp matched, {w.plant_bp:,} by a "
        f"plant, {w.not_plant_bp:,} only by others; best subjects:")
    for s in per.itertuples():
        say(f"      {s.rank}. {s.organism} [{s.organism_group}] {s.accession}: {s.matched_bp:,} bp at "
            f"{s.identity_pct}% identity; {s.title[:70]}")
(out_dir / f"{a.prefix}_summary.txt").write_text("\n".join(L) + "\n")
