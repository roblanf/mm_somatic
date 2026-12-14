#!/usr/bin/env python
"""What the contigs assembled from the unmapped reads are: one row per contig that was searched.

Run by stage_01_genome/Snakefile (rule unm_names). The contigs of at least unmapped.blast_min_len
bases were cut into windows and every window was searched in a BLAST database (megablast), and
the windows without a match were searched again with discontiguous megablast, which also finds
more distant relatives (rules unm_blast, unm_blast_second: the searches of the unplaced contigs).
The second search is slow, so only the windows of the longer contigs were given to it (rule
unm_no_match_long); the column `second_search` says for which contigs.
All windows were also searched in small databases of rRNA genes, and the contigs for sequencing
adapters (rule unm_adapter). Nothing here names a library, a sequence or a position. Naming does
not decide which contig is a decoy.

THE WORDS
  window        a stretch of a contig that was searched on its own (a short contig is one window)
  best match    of a window: the alignment with the highest bit score in the search that found it
  matched       bases of the window covered by at least one alignment of that search
  class         from BLAST's own labels of the best match's organism (scripts/blast_classes.py):
                  plant            every group of the subject is one of --plant-groups
                  fungus           the group's name holds "fungi" or is another of BLAST's fungal groups
                  bacterium, archaeon, virus   by kingdom
                  other eukaryote  another group of kingdom Eukaryota (animals, protists, ...)
                  other            none of these (for example a subject without an organism)
                A contig's class is the class with the most matched bases among its windows;
                `no match` if no window matched in either search.
  adapter       a contig that holds a sequencing adapter (--adapter) has class `adapter`, whatever
                its windows match. Adapter is also in many database entries, so such a contig
                finds short, near-perfect matches to unrelated organisms. Its BLAST columns are
                kept, and `blast_class` says what the class would have been.
A search keeps 50 subjects per window and 20 alignments per subject. BLAST only finds sequence
that is similar to something in the database: `no match` does not mean foreign, and a best match
to a plant does not make a stretch eucalypt.

COLUMNS OF --table
  contig, length_bp, gc_pct, decoy       from the contig table (scripts/unmapped_contigs.py)
  reads_round2               reads of all libraries on the decoy in the round with decoys (mapped
                             reads, each read once); 0 for a contig that is not a decoy
  had_mapped, had_mapped_mapq30, had_mapped_proper_mapq30
                             of those reads: the reads that had mapped to the reference in the
                             round without decoys; of them those at mapping quality 30 or more;
                             and of those the reads that were flagged as a proper pair
  windows                    windows of the contig
  windows_megablast, windows_dc_megablast   windows with a match in the first search, and only in the second
  windows_no_match           windows without a match in either
  second_search              yes if the contig's windows without a match in the first search were
                             given to the second search; no if they were not (the contig is then
                             `no match` by megablast alone); empty if every window had a match
  matched_bp, matched_pct    matched bases of all windows, and % of the contig
  class, class_matched_pct   see above; and the share of the matched bases of the class that
                             BLAST gave (blast_class)
  blast_class                the class from the BLAST matches alone; differs from class only for
                             the contigs with an adapter
  adapter, adapter_bp        the adapters found in the contig (names of --adapter, joined by ;),
                             and the bases of the contig they cover; empty and 0 if none
  group, organism            the group and the organism that are the best match of most matched
                             bases within the class
  identity_pct               median identity of the best matches of that class
  organelle                  chloroplast or mitochondrion if the title of that best match says
                             so (titles of mRNA are not counted), else empty
  found_by                   megablast, dc-megablast or both: the searches behind the class
  rrna_database, rrna_organism, rrna_identity_pct, rrna_aligned_bp
                             the best alignment of the contig in the rRNA databases (highest bit
                             score), if any

--by-library: one row per library: its reads on the decoys of each class in the round with decoys,
and the same per million of its reads. The reads on decoys are those of the round comparison
(scripts/round_compare.py), and the script stops if the two counts differ in a library.

--summary: the numbers of the report, in eleven parts. 1 and 2: the classes, for all contigs and
for the decoys. 3: groups and organisms of the best matches. 4: the rRNA matches, each with the
library that has most of its reads. 5: adapter. 6: the decoys without a match by length, and what
the second search made of the long ones. 7: reads per class and library. 8: the decoys with reads
from every library. 9: the libraries that most decoys come from. 10: where the reads on the
decoys were in the round without decoys, by class and for the organisms of --organisms. 11: the
decoys tied to one place in the reference (--tied-min-reads and --tied-min-pct, the rule of
part 6 of the contig summary).
"""
import argparse
import collections
import gzip
import os
import re

import numpy as np
import pandas as pd

from blast_classes import class_of
from blast_tools import columns_of, read_hits

ap = argparse.ArgumentParser()
ap.add_argument("--contigs", required=True, help="contig table of the assembly (unmapped_contigs.py)")
ap.add_argument("--windows", required=True, help="seqkit fx2tab -n -i -l -g of the windows")
ap.add_argument("--hits", required=True)
ap.add_argument("--hits-second", required=True)
ap.add_argument("--second-searched", required=True, help="names of the windows that the second search was given")
ap.add_argument("--rrna-hits", nargs="*", default=[], help="files named <...>_vs_<database>.megablast.tsv")
ap.add_argument("--adapter", required=True, help="seqkit locate table of the adapters in the contigs")
ap.add_argument("--round2-reads", required=True, nargs="+",
                help="files <library>.decoy_reads.tsv: decoy, reads on it in the round with decoys, and of them the reads that had "
                     "mapped without decoys, at mapping quality 30 or more, and as a proper pair at that quality")
ap.add_argument("--organisms", nargs="*", default=[], help="organisms whose decoys get a line of their own in section 10")
ap.add_argument("--decoys-libraries", required=True, help="one row per library of the round comparison (round_compare.py)")
ap.add_argument("--contig-prefix", required=True, help="a contig is named <contig prefix>_<number> ...")
ap.add_argument("--decoy-prefix", required=True, help="... and as a decoy <decoy prefix>_<number>")
ap.add_argument("--columns", required=True)
ap.add_argument("--plant-groups", required=True, nargs="+")
ap.add_argument("--table", required=True)
ap.add_argument("--by-library", required=True)
ap.add_argument("--no-match-lengths", type=int, nargs="+", required=True, help="lower ends of the length classes of section 6")
ap.add_argument("--top-libraries", type=int, required=True, help="libraries listed in section 9")
ap.add_argument("--tied-min-reads", type=int, required=True,
                help="section 11: a decoy is tied to a place in the reference if it has this many reads whose mate mapped ...")
ap.add_argument("--tied-min-pct", type=float, required=True,
                help="... and this share of those mates, in percent, in one window (the rule of part 6 of the contig summary)")
ap.add_argument("--top-libraries-min-decoys", type=int, required=True, help="a class is listed there with at least this many decoys")
ap.add_argument("--summary", required=True)
a = ap.parse_args()

PLANT = set(a.plant_groups)
ORGANELLE = (("chloroplast", re.compile(r"chloroplast|plastid", re.I)), ("mitochondrion", re.compile(r"mitochondri", re.I)))
NOT_GENOMIC = re.compile(r"mRNA|\bcDNA\b", re.I)


def organelle_of(title):
    if NOT_GENOMIC.search(title):
        return ""
    for name, rx in ORGANELLE:
        if rx.search(title):
            return name
    return ""


contigs = pd.read_csv(a.contigs, sep="\t", usecols=["contig", "length_bp", "gc_pct", "decoy", "reads_neither", "depth", "libraries",
                                                    "top_library", "top_library_pct", "anchored_reads", "anchor", "anchor_pct"],
                      dtype={"contig": str, "decoy": str, "top_library": str, "anchor": str}, keep_default_na=False)
contigs["anchor_pct"] = pd.to_numeric(contigs.anchor_pct, errors="coerce")
win = pd.read_csv(a.windows, sep="\t", header=None, names=["window", "length_bp", "gc_pct"], dtype={"window": str})
win["contig"] = win.window.str.replace(r"_sliding:\d+-\d+$", "", regex=True)
searched = contigs[contigs.contig.isin(set(win.contig))].reset_index(drop=True)
if win.groupby("contig").length_bp.sum().reindex(searched.contig).to_numpy().tolist() != searched.length_bp.tolist():
    raise SystemExit("the windows do not add up to the contigs")

# reads on every decoy in the round with decoys, per library
lt = pd.read_csv(a.decoys_libraries, sep="\t", keep_default_na=False, dtype={"library": str, "branch": str}).set_index("library")   # "NA" is a library name
r2, had = {}, []
for path in a.round2_reads:
    s = pd.read_csv(path, sep="\t", header=None, names=["decoy", "reads", "had_mapped", "had_mapped_mapq30", "had_mapped_proper_mapq30"],
                    dtype={"decoy": str}, keep_default_na=False).set_index("decoy")
    r2[os.path.basename(path).split(".")[0]] = s.reads
    had.append(s.drop(columns="reads"))
if set(r2) != set(lt.index):
    raise SystemExit("the libraries with reads on decoys are not those of the round comparison")
R2 = pd.DataFrame(r2).fillna(0).astype(int)[list(lt.index)]                       # decoys x libraries
HAD = pd.concat(had).groupby(level=0).sum().reindex(R2.index, fill_value=0)       # decoys x the three counts
rename = lambda idx: idx.str.replace(f"^{re.escape(a.decoy_prefix)}_", f"{a.contig_prefix}_", regex=True)
R2.index, HAD.index = rename(R2.index), rename(HAD.index)
if "was_mapped" in lt.columns and HAD.had_mapped.sum() != lt.was_mapped.astype(int).sum():
    raise SystemExit("the reads that had mapped differ from the round comparison")
if set(R2.index) - set(contigs.contig[contigs.decoy == "yes"]):
    raise SystemExit("reads on a sequence that is not a decoy of the contig table")
if (R2.sum().to_numpy() != lt.on_decoys.astype(int).to_numpy()).any():
    raise SystemExit("the reads on decoys of a library differ from the round comparison")
reads_round2 = R2.sum(axis=1)

cols = columns_of(a.columns)


def best_and_matched(path, label):
    """Per window of one search: its best alignment, and the bases covered by any alignment."""
    h = read_hits(path, cols)
    if not len(h):
        return pd.DataFrame(columns=["window", "found_by", "matched_bp", "identity", "organism", "organism_group", "kingdom", "title"])
    lo, hi = np.minimum(h.qstart, h.qend).to_numpy(), np.maximum(h.qstart, h.qend).to_numpy()
    h = h.assign(lo=lo, hi=hi).sort_values(["query", "lo", "hi"], kind="stable")
    prev = h.groupby("query", sort=False).hi.transform(lambda x: x.cummax().shift(fill_value=0))
    new = np.clip(h.hi.to_numpy() - np.maximum(h.lo.to_numpy() - 1, prev.to_numpy()), 0, None)
    matched = pd.Series(new, index=h["query"].to_numpy()).groupby(level=0).sum()
    best = h.sort_values(["query", "bitscore"], ascending=[True, False], kind="stable").drop_duplicates("query")
    out = best[["query", "identity", "organism", "organism_group", "kingdom", "title"]].rename(columns={"query": "window"})
    out["matched_bp"] = out.window.map(matched).to_numpy()
    out["found_by"] = label
    return out


first = best_and_matched(a.hits, "megablast")
first_windows = set(first.window)
second = best_and_matched(a.hits_second, "dc-megablast")
searched_second = set(open(a.second_searched).read().split())
if set(second.window) - searched_second:
    raise SystemExit("the second search has a window that it was not given")
if set(first.window) & set(second.window):
    raise SystemExit("the second search has a window that the first search had found already")
B = pd.concat([first, second], ignore_index=True)
unknown = set(B.window) - set(win.window)
if unknown:
    raise SystemExit(f"a search has a query that is not a window, e.g. {sorted(unknown)[0]}")
B["contig"] = B.window.str.replace(r"_sliding:\d+-\d+$", "", regex=True)
B["cls"] = [class_of(g, k, PLANT) for g, k in zip(B.organism_group, B.kingdom)]
B["organelle"] = [organelle_of(t) for t in B.title]

rrna = {}
for path in a.rrna_hits:
    db = re.search(r"_vs_(.+)\.megablast\.tsv$", path).group(1)
    h = read_hits(path, cols)
    if not len(h):
        continue
    h["contig"] = h["query"].str.replace(r"_sliding:\d+-\d+$", "", regex=True)
    for r in h.sort_values("bitscore", ascending=False).drop_duplicates("contig").itertuples():
        if r.contig not in rrna or r.bitscore > rrna[r.contig][0]:
            rrna[r.contig] = (r.bitscore, db, r.organism, r.identity, r.length)

# adapters: per contig, which ones, and the bases they cover (overlapping matches counted once)
ad = pd.read_csv(a.adapter, sep="\t", dtype={"seqID": str})
adapter = {}
for contig, g in ad.groupby("seqID", sort=False):
    covered, reach = 0, 0
    for lo, hi in sorted(zip(g.start, g.end)):
        covered += max(0, hi - max(lo - 1, reach))
        reach = max(reach, hi)
    adapter[contig] = (";".join(sorted(set(g.patternName))), covered)

n_windows = win.groupby("contig").size()
second_of = {}                                 # contig -> were its unmatched windows searched a second time
for w_, c_ in zip(win.window, win.contig):
    if w_ not in first_windows:
        second_of[c_] = second_of.get(c_, True) and (w_ in searched_second)
by_contig = dict(tuple(B.groupby("contig", sort=False)))
rows = []
for c in searched.itertuples():
    r = dict(contig=c.contig, length_bp=c.length_bp, gc_pct=c.gc_pct, decoy=c.decoy, reads_round2=int(reads_round2.get(c.contig, 0)),
             **{k: int(v) for k, v in (HAD.loc[c.contig] if c.contig in HAD.index else HAD.iloc[0] * 0).items()},
             windows=int(n_windows[c.contig]),
             windows_megablast=0, windows_dc_megablast=0, windows_no_match=int(n_windows[c.contig]), matched_bp=0, matched_pct=0.0,
             **{"class": "no match"}, class_matched_pct=np.nan, blast_class="no match", adapter="", adapter_bp=0,
             second_search={True: "yes", False: "no"}.get(second_of.get(c.contig), ""),
             group="", organism="", identity_pct=np.nan, organelle="", found_by="",
             rrna_database="", rrna_organism="", rrna_identity_pct=np.nan, rrna_aligned_bp=np.nan)
    g = by_contig.get(c.contig)
    if g is not None:
        per_class = g.groupby("cls").matched_bp.sum()
        cls = per_class.idxmax()
        k = g[g.cls == cls]
        weight = lambda col: k.groupby(col).matched_bp.sum().idxmax()
        organelle = k.groupby("organelle").matched_bp.sum()
        r.update(windows_megablast=int((g.found_by == "megablast").sum()), windows_dc_megablast=int((g.found_by == "dc-megablast").sum()),
                 windows_no_match=int(n_windows[c.contig] - len(g)), matched_bp=int(g.matched_bp.sum()),
                 matched_pct=100 * g.matched_bp.sum() / c.length_bp, class_matched_pct=100 * per_class.max() / per_class.sum(),
                 group=weight("organism_group"), organism=weight("organism"), identity_pct=float(k.identity.median()),
                 organelle=organelle.idxmax() if organelle.idxmax() and organelle.max() >= 0.5 * k.matched_bp.sum() else "",
                 found_by="both" if k.found_by.nunique() > 1 else k.found_by.iloc[0])
        r["class"] = r["blast_class"] = cls
    if c.contig in adapter:
        r["adapter"], r["adapter_bp"] = adapter[c.contig]
        r["class"] = "adapter"
    if c.contig in rrna:
        _, db, organism, identity, aligned = rrna[c.contig]
        r.update(rrna_database=db, rrna_organism=organism, rrna_identity_pct=identity, rrna_aligned_bp=aligned)
    rows.append(r)
T = pd.DataFrame(rows)
opener = gzip.open if a.table.endswith(".gz") else open
with opener(a.table, "wt") as fh:
    T.to_csv(fh, sep="\t", index=False, float_format="%.2f")

# ------------------------------------------------------------------ summary
L = []


def say(text=""):
    L.append(text)


say("The contigs assembled from the unmapped reads, named: summary")
say("==============================================================")
say()
say(f"Contigs searched: {len(T):,} ({T.length_bp.sum():,} bases); of them decoys: {(T.decoy == 'yes').sum():,} "
    f"({T.length_bp[T.decoy == 'yes'].sum():,} bases)")
say(f"Windows: {len(win):,}; with a match in megablast {len(first):,}; only in discontiguous megablast {len(second):,}; in neither {len(win) - len(B):,}")
say(f"Windows given to the second search: {len(searched_second):,} of the {len(win) - len(first):,} without a match in megablast "
    f"({win.length_bp[win.window.isin(searched_second)].sum():,} of {win.length_bp[~win.window.isin(first_windows)].sum():,} bases)")
nm = T[T["class"] == "no match"]
say(f"Contigs of class `no match`: {len(nm):,} ({nm.length_bp.sum():,} bases); of them searched twice {(nm.second_search == 'yes').sum():,} "
    f"({nm.length_bp[nm.second_search == 'yes'].sum():,} bases), by megablast alone {(nm.second_search == 'no').sum():,} "
    f"({nm.length_bp[nm.second_search == 'no'].sum():,} bases)")
say()
for label, t in (("1. All contigs searched", T), ("2. The decoys", T[T.decoy == "yes"])):
    say(f"{label}, by class")
    say("   reads: on the contigs in the round with decoys, all libraries together (only decoys have any)")
    say("   class              contigs        bases   % of bases        reads   % of reads   median identity %   GC % (median)")
    by = t.groupby("class").agg(contigs=("contig", "size"), bases=("length_bp", "sum"), reads=("reads_round2", "sum"),
                                identity=("identity_pct", "median"), gc=("gc_pct", "median"))
    for cls, r in by.sort_values("bases", ascending=False).iterrows():
        ident = f"{r.identity:.1f}" if not np.isnan(r.identity) else "-"
        say(f"   {cls:<16} {int(r.contigs):>9,} {int(r.bases):>12,} {100 * r.bases / max(1, t.length_bp.sum()):>12.1f} "
            f"{int(r.reads):>12,} {100 * r.reads / max(1, t.reads_round2.sum()):>12.1f} {ident:>19} {r.gc:>15.1f}")
    say()
d = T[T.decoy == "yes"]
if d.reads_round2.sum() != reads_round2.sum():
    raise SystemExit("reads on a decoy that was not searched")
say("3. The decoys: the groups and organisms that are the best match of most bases")
for cls in ("plant", "fungus", "bacterium", "other eukaryote", "virus", "archaeon", "other"):
    k = d[d["class"] == cls]
    if not len(k):
        continue
    groups = k.groupby("group").length_bp.sum().sort_values(ascending=False).head(6)
    say(f"   {cls}: groups: " + "; ".join(f"{g} {bp:,}" for g, bp in groups.items()))
    organisms = k.groupby("organism").length_bp.sum().sort_values(ascending=False).head(8)
    say(f"   {' ' * len(cls)}  organisms: " + "; ".join(f"{o} {bp:,}" for o, bp in organisms.items()))
    org = k[k.organelle != ""].groupby("organelle").length_bp.sum()
    if len(org):
        say(f"   {' ' * len(cls)}  best match is organelle DNA: " + "; ".join(f"{o} {bp:,} bases" for o, bp in org.items()))
say()
say("4. rRNA genes: contigs with an alignment in the rRNA databases")
r = T[T.rrna_database != ""]
say(f"   contigs: {len(r):,} (decoys: {(r.decoy == 'yes').sum():,})")
say("   one row per contig, longest alignment first; reads: on the contig in the round with decoys; library: the one with most of them")
say("   contig             bases   class             database               organism of the best match                         identity %   aligned"
    "      reads   libraries   library, its %")
for x in r.sort_values(["rrna_aligned_bp", "rrna_identity_pct", "contig"], ascending=[False, False, True]).to_dict("records"):
    per = R2.loc[x["contig"]] if x["contig"] in R2.index else None
    where_ = f"{int(per.sum()):>10,} {int((per > 0).sum()):>11,}   {per.idxmax()} {100 * per.max() / per.sum():.1f}" if per is not None and per.sum() else f"{0:>10,} {0:>11,}   -"
    say(f"   {x['contig']:<16} {x['length_bp']:>7,}   {x['class']:<17} {x['rrna_database']:<22} {x['rrna_organism']:<50} {x['rrna_identity_pct']:>10.1f} "
        f"{int(x['rrna_aligned_bp']):>9,} {where_}")
say()
say("5. Sequencing adapter: the contigs that hold one (class `adapter`)")
k = T[T.adapter != ""]
say(f"   contigs: {len(k):,} ({k.length_bp.sum():,} bases; adapter itself covers {int(k.adapter_bp.sum()):,}); "
    f"decoys among them: {(k.decoy == 'yes').sum():,} ({k.length_bp[k.decoy == 'yes'].sum():,} bases)")
say("   by the adapters found: " + "; ".join(f"{name} {n:,}" for name, n in k.adapter.value_counts().items()))
say("   by what BLAST alone would have called them: " + "; ".join(f"{name} {n:,}" for name, n in k.blast_class.value_counts().items()))
short = set(adapter) - set(T.contig)
say(f"   contigs with an adapter that were too short to be searched: {len(short):,}")
held = contigs[contigs.contig.isin(set(adapter))].reads_neither.sum()
say(f"   reads from pairs with neither end mapped that map back to them: {held:,} of {contigs.reads_neither.sum():,} on all contigs "
    f"({100 * held / max(1, contigs.reads_neither.sum()):.1f}%)")
# per library: reads on the decoys with an adapter in the round with decoys, per million of its reads
per = R2.loc[R2.index.isin(set(adapter))].sum()
if "on_adapter_decoys" in lt.columns and (per.to_numpy() != lt.on_adapter_decoys.astype(int).to_numpy()).any():
    raise SystemExit("the reads on the decoys with an adapter differ from the round comparison")
total = lt.reads_after.astype(int)
pm = (1e6 * per / total).sort_values(ascending=False)
say(f"   reads on them in the round with decoys: {int(per.sum()):,} of {int(reads_round2.sum()):,} on all decoys "
    f"({100 * per.sum() / max(1, reads_round2.sum()):.1f}%)")
say(f"   per million reads of a library: median {pm.median():,.0f}, lowest {pm.min():,.0f} ({pm.idxmin()}), "
    f"highest {pm.max():,.0f} ({pm.idxmax()})")
say("   the five libraries with most: " + "; ".join(f"{lib} {v:,.0f}" for lib, v in pm.head(5).items()))
say()
say("6. The decoys of class `no match`, by length")
say("   second search: contigs whose windows were also given to the slower search")
say("   length, bases       contigs        bases   % of the reads on decoys   GC % (median)   given to the second search")
k = d[d["class"] == "no match"]
edges = sorted(a.no_match_lengths) + [np.inf]
for lo, hi in zip(edges[:-1], edges[1:]):
    g = k[(k.length_bp >= lo) & (k.length_bp < hi)]
    label = f"{lo:,} to {int(hi) - 1:,}" if np.isfinite(hi) else f"{lo:,} or more"
    gc = f"{g.gc_pct.median():.1f}" if len(g) else "-"
    say(f"   {label:<17} {len(g):>9,} {g.length_bp.sum():>12,} {100 * g.reads_round2.sum() / max(1, d.reads_round2.sum()):>26.1f} {gc:>15} "
        f"{(g.second_search == 'yes').sum():>28,}")
if len(k) and k.length_bp.min() < edges[0]:
    raise SystemExit("a decoy is shorter than the first length class")
# what the second search made of the decoys that megablast had left without any match
k = d[(d.second_search == "yes") & (d.windows_megablast == 0)]
say(f"   the decoys that megablast left without any match and that were given to the second search: {len(k):,} "
    f"({k.length_bp.sum():,} bases, {k.reads_round2.sum():,} reads); their class now:")
say("   class              decoys        bases        reads   median identity %   GC % (median)")
for cls, g in sorted(k.groupby("class"), key=lambda x: -x[1].length_bp.sum()):
    ident = f"{g.identity_pct.median():.1f}" if g.identity_pct.notna().any() else "-"
    say(f"   {cls:<16} {len(g):>8,} {g.length_bp.sum():>12,} {g.reads_round2.sum():>12,} {ident:>19} {g.gc_pct.median():>15.1f}")

say()
say("7. Reads on the decoys by class, per library, in the round with decoys")
cls_of = d.set_index("contig")["class"]
by_lib = R2.groupby(cls_of.reindex(R2.index).to_numpy()).sum().T                 # libraries x classes
order = list(d.groupby("class").reads_round2.sum().sort_values(ascending=False).index)
by_lib = by_lib.reindex(index=list(lt.index), columns=order, fill_value=0)
out = pd.DataFrame({"library": by_lib.index, "branch": lt.branch.to_numpy(),
                    "reads": lt.reads_after.astype(int).to_numpy(), "on_decoys": by_lib.sum(axis=1).to_numpy()})
for c in order:
    out[c.replace(" ", "_")] = by_lib[c].to_numpy()
for c in order:
    out[c.replace(" ", "_") + "_per_million"] = (1e6 * by_lib[c].to_numpy() / out.reads.to_numpy()).round(1)
out.to_csv(a.by_library, sep="\t", index=False)
say("   per million reads of a library")
say("   class              median     lowest             highest            the three branches with most (their libraries together)")
branch_reads = out.groupby("branch").reads.sum()
for c in order:
    pm_ = pd.Series(1e6 * by_lib[c].to_numpy() / out.reads.to_numpy(), index=out.library)
    br = (1e6 * out.groupby("branch")[c.replace(" ", "_")].sum() / branch_reads).sort_values(ascending=False).head(3)
    say(f"   {c:<16} {pm_.median():>8,.1f} {pm_.min():>10,.1f} ({pm_.idxmin()}) {pm_.max():>12,.1f} ({pm_.idxmax()})   "
        + "; ".join(f"{b} {v:,.1f}" for b, v in br.items()))

say()
n_lib = len(lt)
say(f"8. The decoys with reads from every one of the {n_lib} libraries")
say("   Sequence of the plant that the assembly lacks would be such a decoy: spread evenly over the")
say(f"   libraries (the library with most reads has about {100 / n_lib:.0f}% of them) and at the depth of the plant.")
every = d.merge(contigs[["contig", "depth", "libraries", "top_library", "top_library_pct"]], on="contig", validate="one_to_one")
every = every[every.libraries == n_lib]
say(f"   decoys: {len(every):,}; by class: " + "; ".join(f"{k} {v:,}" for k, v in every["class"].value_counts().items()))
say("   contig             bases   GC %      depth   library with most reads, its %   class             organism of the best match")
for r in every.sort_values("contig").to_dict("records"):
    say(f"   {r['contig']:<16} {r['length_bp']:>7,} {r['gc_pct']:>6.1f} {r['depth']:>10,.1f}   {r['top_library']:>6} {r['top_library_pct']:>6.1f}"
        f"                   {r['class']:<17} {r['organism']}")

say()
say(f"9. Where the decoys come from: for every decoy the library with most reads on it; the {a.top_libraries} libraries with most bases of decoys")
say("   reads: of pairs with neither end mapped, that map back to the contig (scripts/unmapped_contigs.py)")
say(f"   classes with at least {a.top_libraries_min_decoys} decoys in the library; organisms: the three that are the best match of most bases")
say("   library   class              decoys        bases   GC % (median)   the library's share of the decoy's reads, median %   organisms")
src = d.merge(contigs[["contig", "top_library", "top_library_pct"]], on="contig", validate="one_to_one")
for lib in src.groupby("top_library").length_bp.sum().sort_values(ascending=False).head(a.top_libraries).index:
    g = src[src.top_library == lib]
    for cls, k in sorted(g.groupby("class"), key=lambda x: -x[1].length_bp.sum()):
        if len(k) < a.top_libraries_min_decoys:
            continue
        orgs = k[k.organism != ""].groupby("organism").length_bp.sum().sort_values(ascending=False).head(3)
        say(f"   {lib:<9} {cls:<16} {len(k):>8,} {k.length_bp.sum():>12,} {k.gc_pct.median():>15.1f} {k.top_library_pct.median():>52.1f}   "
            + "; ".join(orgs.index))

say()
say("10. The reads on the decoys, by class: where they were in the round without decoys")
say("    had mapped: to the reference without decoys; mapq30: at mapping quality 30 or more; proper pair: flagged so there")
say("    class or organism      decoys   reads on them   had mapped       %   at mapq30       %   as a proper pair at mapq30       %")


def where(label, g):
    n = max(1, g.reads_round2.sum())
    say(f"    {label:<20} {len(g):>8,} {g.reads_round2.sum():>15,} {g.had_mapped.sum():>12,} {100 * g.had_mapped.sum() / n:>7.1f} "
        f"{g.had_mapped_mapq30.sum():>11,} {100 * g.had_mapped_mapq30.sum() / n:>7.1f} {g.had_mapped_proper_mapq30.sum():>28,} "
        f"{100 * g.had_mapped_proper_mapq30.sum() / n:>7.1f}")


for cls in order:
    where(cls, d[d["class"] == cls])
where("all decoys", d)
for organism in a.organisms:
    where(organism, d[(d.organism == organism) & (d["class"] != "adapter")])

say()
say(f"11. The decoys tied to one place in the reference: {a.tied_min_reads} or more of their reads have a mate that mapped,")
say(f"    and {a.tied_min_pct:g}% or more of those mates sit in one window (columns anchored_reads, anchor and anchor_pct of the contig table)")
say("    libraries: with reads on the decoy in the round with decoys; top library: the one with most of them; both as medians over the decoys")
tied = d.merge(contigs[["contig", "anchored_reads", "anchor", "anchor_pct"]], on="contig", validate="one_to_one")
tied = tied[(tied.anchored_reads >= a.tied_min_reads) & (tied.anchor_pct >= a.tied_min_pct)].copy()
tied["sequence"] = tied.anchor.str.rsplit(":", n=1).str[0]
r2 = R2.reindex(tied.contig, fill_value=0)
tied["n_libraries"] = (r2 > 0).sum(axis=1).to_numpy()
tied["top"] = r2.idxmax(axis=1).to_numpy()
tied["top_pct"] = (100 * r2.max(axis=1) / r2.sum(axis=1).clip(lower=1)).to_numpy()
say(f"    decoys: {len(tied):,} ({tied.length_bp.sum():,} bases); by class: "
    + "; ".join(f"{k} {len(g):,} ({g.length_bp.sum():,} bases)" for k, g in sorted(tied.groupby("class"), key=lambda x: -x[1].length_bp.sum())))
say("    sequence of the reference       class             decoys        bases        reads   GC % (median)   libraries   top library on most decoys, its % (median)")
for (seq, cls), g in sorted(tied.groupby(["sequence", "class"]), key=lambda x: (x[0][0], -x[1].length_bp.sum())):
    top = g.top.value_counts().index[0]
    say(f"    {seq:<31} {cls:<16} {len(g):>7,} {g.length_bp.sum():>12,} {g.reads_round2.sum():>12,} {g.gc_pct.median():>15.1f} {g.n_libraries.median():>11.0f}   "
        f"{top} {g.top_pct[g.top == top].median():.1f}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
