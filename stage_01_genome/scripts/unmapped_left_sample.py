#!/usr/bin/env python
"""What the reads are that do not map to the reference with decoys either: a sample, searched in a
BLAST database.

Run by stage_01_genome/Snakefile (rule unm_left_table). From every library the same number of
reads was drawn at random from each of two kinds of read that did not map in the second round
(rule unm_left_reads), and every read was searched with megablast (rule unm_left_blast, the
settings of the other searches of this stage). Nothing here names a library or an organism.

THE WORDS
  kind        neither   the first read of a pair of which neither end mapped
              one       a read that did not map and whose mate did
  best match  the alignment of the read with the highest bit score
  class       of the best match's organism (scripts/blast_classes.py); `no match` without one
megablast finds sequence that is close to something in the database. A read without a match is
not thereby of an unknown organism: it may be of poor quality, or of a relative too distant for
this search. What this check can show is DNA of an organism whose genome is in the database, such
as a human's or a laboratory strain's, which could be given to the mapping as one more decoy.

The sample is the same number of reads from every library, whatever the library holds. To say
something about all the reads that do not map, each library's shares are multiplied by the number
of such reads it has (samtools flagstat of the round with decoys: reads that did not map, and of
them those with a mapped mate, which flagstat counts as `singletons`) and added up. Of kind
`neither` only the first read of each pair was sampled; the second is taken to be like it.

--table: one row per library and kind: the library's reads of this kind, reads sampled, reads
with a match, reads per class, the organism that is the best match of most reads and its reads.
"""
import argparse
import collections
import re

import pandas as pd

from blast_classes import CLASSES, class_of
from blast_tools import columns_of, read_hits

ap = argparse.ArgumentParser()
ap.add_argument("--reads", required=True, help="seqkit fx2tab -n -i -l of the sampled reads; a read is named <library>__<kind>__<name>")
ap.add_argument("--composition", required=True, help="seqkit fx2tab -n -i -l -g -B A -B C -B G -B T of the sampled reads")
ap.add_argument("--flagstat-dir", required=True, help="<library>.flagstat.txt of the round with decoys")
ap.add_argument("--hits", required=True)
ap.add_argument("--columns", required=True)
ap.add_argument("--plant-groups", required=True, nargs="+")
ap.add_argument("--libraries", required=True)
ap.add_argument("--table", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

PLANT = set(a.plant_groups)
reads = pd.read_csv(a.reads, sep="\t", header=None, names=["read", "length"], dtype={"read": str})
reads[["library", "kind", "name"]] = reads["read"].str.split("__", n=2, expand=True)
if reads["read"].duplicated().any():
    raise SystemExit("a read is in the sample twice")
libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)      # "NA" is a library name
branch_of = dict(zip(libs.library, libs.branch))
comp = pd.read_csv(a.composition, sep="\t", header=None, names=["read", "length", "gc", "A", "C", "G", "T"], dtype={"read": str})
reads = reads.merge(comp.drop(columns="length"), on="read", how="left", validate="one_to_one")
if reads.gc.isna().any():
    raise SystemExit("a sampled read has no composition")
reads["one_base_half"] = reads[["A", "C", "G", "T"]].max(axis=1) >= 50


def flagstat(lib):
    """Reads of a library that did not map in the round with decoys, by kind."""
    n = {}
    for line in open(f"{a.flagstat_dir}/{lib}.flagstat.txt"):
        m = re.match(r"(\d+) \+ \d+ (primary mapped|primary|singletons)( \(.*)?$", line.rstrip("\n"))
        if m:
            n[m.group(2)] = int(m.group(1))
    if set(n) != {"primary", "primary mapped", "singletons"}:
        raise SystemExit(f"{lib}: flagstat does not have the three counts")
    return {"neither": n["primary"] - n["primary mapped"] - n["singletons"], "one": n["singletons"], "all": n["primary"]}


in_library = {lib: flagstat(lib) for lib in sorted(reads.library.unique())}
all_reads = sum(v["all"] for v in in_library.values())

h = read_hits(a.hits, columns_of(a.columns))
unknown = set(h["query"]) - set(reads["read"])
if unknown:
    raise SystemExit(f"the search has a query that is not a sampled read, e.g. {sorted(unknown)[0]}")
best = h.sort_values(["query", "bitscore"], ascending=[True, False], kind="stable").drop_duplicates("query")
best = best.assign(cls=[class_of(g, k, PLANT) for g, k in zip(best.organism_group, best.kingdom)])
reads = reads.merge(best[["query", "identity", "length", "organism", "organism_group", "cls"]].rename(
    columns={"query": "read", "length": "aligned"}), on="read", how="left")
reads["cls"] = reads.cls.fillna("no match")

rows = []
for (lib, kind), g in reads.groupby(["library", "kind"], sort=True):
    r = dict(library=lib, branch=branch_of.get(lib, ""), kind=kind, reads_of_this_kind=in_library[lib][kind],
             reads=len(g), with_match=int((g.cls != "no match").sum()))
    for c in CLASSES:
        r[c.replace(" ", "_")] = int((g.cls == c).sum())
    top = g.organism.dropna().value_counts()
    r["top_organism"], r["top_organism_reads"] = (top.index[0], int(top.iloc[0])) if len(top) else ("", 0)
    rows.append(r)
T = pd.DataFrame(rows)
T.to_csv(a.table, sep="\t", index=False)

L = []


def say(text=""):
    L.append(text)


say("The reads that do not map to the reference with decoys: a sample, searched with megablast")
say("==========================================================================================")
say()
say(f"Libraries: {reads.library.nunique()}. Reads sampled: {len(reads):,} ({reads.length.sum():,} bases).")
for n, kind in enumerate(sorted(reads.kind.unique()), 1):
    g = reads[reads.kind == kind]
    per_lib = g.groupby("library").size()
    say()
    say(f"{n}. Kind `{kind}`: {len(g):,} reads; per library {per_lib.min():,} to {per_lib.max():,}")
    say("   class              reads   % of reads   identity %, median   aligned bases, median   libraries with such a read")
    for c in list(CLASSES) + ["no match"]:
        k = g[g.cls == c]
        if not len(k):
            continue
        ident = f"{k.identity.median():.1f}" if c != "no match" else "-"
        al = f"{k.aligned.median():.0f}" if c != "no match" else "-"
        say(f"   {c:<16} {len(k):>7,} {100 * len(k) / len(g):>12.1f} {ident:>20} {al:>23} {k.library.nunique():>28}")
    say("   the organisms that are the best match of most reads (reads; libraries; median identity %; class):")
    m = g[g.cls != "no match"]
    counts = collections.Counter(m.organism)
    for organism, k in counts.most_common(15):
        o = m[m.organism == organism]
        say(f"     {organism:<50} {k:>6,} {o.library.nunique():>4} {o.identity.median():>7.1f}   {o.cls.iloc[0]}")
    per = g.assign(matched=g.cls != "no match").groupby("library").matched.mean() * 100
    say(f"   reads with a match, per library: median {per.median():.1f}%, lowest {per.min():.1f}% ({per.idxmin()}), highest {per.max():.1f}% ({per.idxmax()})")
    for c in ("plant", "fungus", "bacterium", "other eukaryote"):
        share = g.assign(x=g.cls == c).groupby("library").x.mean() * 100
        say(f"   class {c}, per library: median {share.median():.1f}%, highest {share.max():.1f}% ({share.idxmax()})")

say()
say(f"3. Scaled to all the reads that do not map ({all_reads:,} reads in {len(in_library)} libraries)")
say("   each library's share in its sample, times its reads of the kind, added up")
for kind in sorted(reads.kind.unique()):
    g = reads[reads.kind == kind]
    total = sum(v[kind] for v in in_library.values())
    weight = g.library.map(lambda lib: in_library[lib][kind]) / g.groupby("library").read.transform("size")
    say(f"   kind `{kind}`: {total:,} reads ({100 * total / all_reads:.3f}% of all reads)")
    say("     class              reads, estimate   % of the kind   per million of all reads")
    for c in list(CLASSES) + ["no match"]:
        est = weight[g.cls == c].sum()
        if est:
            say(f"     {c:<16} {est:>17,.0f} {100 * est / total:>15.1f} {1e6 * est / all_reads:>26.1f}")
    for organism in collections.Counter(g.organism.dropna()).most_common(3):
        est = weight[g.organism == organism[0]].sum()
        say(f"     {organism[0]}: {est:,.0f} reads, {1e6 * est / all_reads:.1f} per million of all reads")

say()
say("4. What the reads look like (reads sampled)")
say("   kind      best match   reads   GC %, median   reads of which one base is half or more, %")
for kind in sorted(reads.kind.unique()):
    for label, g in (("with one", reads[(reads.kind == kind) & (reads.cls != "no match")]),
                     ("none", reads[(reads.kind == kind) & (reads.cls == "no match")])):
        say(f"   {kind:<9} {label:<10} {len(g):>7,} {g.gc.median():>14.1f} {100 * g.one_base_half.mean():>44.1f}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
