#!/usr/bin/env python
"""The pairs of which one end mapped and the other did not: which end it is, and its base quality.

Run by stage_01_genome/Snakefile (rule unm_one_quality). The pairs are those collected after the
first round of mapping (rule unm_collect: both reads of each pair as FASTQ, and for the mapped end
which read of the pair it is). For every read, seqkit gives the length, the GC content and the
mean base quality (rule unm_one_quality_reads: seqkit fx2tab -n -i -l -g -q; seqkit averages the
error probabilities of the bases and gives the quality of that average). Nothing here names a
library.

THE WORDS
  unmapped end   the read of the pair that did not map; mapped end: its mate
  low quality    a read with a mean base quality below --low-quality

--table: one row per library: pairs; the share of pairs in which the unmapped end is read 2; for
the unmapped ends and for the mapped ends the median of the reads' mean base quality, the share
of reads of low quality and the mean GC content.
"""
import argparse

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--libraries", required=True)
ap.add_argument("--reads-dir", required=True, help="<library>.one_mapped_ends.tsv.gz")
ap.add_argument("--quality-dir", required=True, help="<library>.R1.tsv and <library>.R2.tsv from seqkit fx2tab")
ap.add_argument("--low-quality", type=float, required=True)
ap.add_argument("--table", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)      # "NA" is a library name
libraries = list(dict.fromkeys(libs.library))
branch_of = dict(zip(libs.library, libs.branch))

rows, pooled = [], []
for lib in libraries:
    ends = pd.read_csv(f"{a.reads_dir}/{lib}.one_mapped_ends.tsv.gz", sep="\t", header=None, usecols=[0, 1],
                       names=["read", "mapped_end"], dtype={"read": str, "mapped_end": int})
    if ends.read.duplicated().any():
        raise SystemExit(f"{lib}: a pair has two mapped ends")
    both = []
    for n in (1, 2):
        q = pd.read_csv(f"{a.quality_dir}/{lib}.R{n}.tsv", sep="\t", header=None, usecols=[0, 1, 2, 3],
                        names=["read", "length", "gc", "quality"], dtype={"read": str})
        both.append(q.assign(end=n))
    q = pd.concat(both, ignore_index=True).merge(ends, on="read", how="left", validate="many_to_one")
    if q.mapped_end.isna().any() or len(q) != 2 * len(ends):
        raise SystemExit(f"{lib}: the reads and the list of mapped ends do not agree")
    q["mapped"] = q.end == q.mapped_end
    un, ma = q[~q.mapped], q[q.mapped]
    rows.append(dict(
        library=lib, branch=branch_of[lib], pairs=len(ends),
        unmapped_end_is_read2_pct=100 * (un.end == 2).mean(),
        unmapped_quality_median=un.quality.median(), unmapped_low_quality_pct=100 * (un.quality < a.low_quality).mean(),
        unmapped_gc_pct=un.gc.mean(), unmapped_length_mean=un.length.mean(),
        mapped_quality_median=ma.quality.median(), mapped_low_quality_pct=100 * (ma.quality < a.low_quality).mean(),
        mapped_gc_pct=ma.gc.mean(), mapped_length_mean=ma.length.mean()))
    pooled.append(q[["end", "mapped", "quality", "gc"]])
T = pd.DataFrame(rows)
T.round(2).to_csv(a.table, sep="\t", index=False)
P = pd.concat(pooled, ignore_index=True)
un, ma = P[~P.mapped], P[P.mapped]

L = []


def say(text=""):
    L.append(text)


def three(col):
    s = T.set_index("library")[col]
    return f"median {s.median():.1f}, lowest {s.min():.1f} ({s.idxmin()}), highest {s.max():.1f} ({s.idxmax()})"


say("The pairs with one end mapped: which end did not map, and its base quality")
say("=========================================================================")
say()
say(f"Libraries: {len(T)}. Pairs: {len(un):,} (collected after the first round of mapping).")
say(f"Low quality: a read with a mean base quality below {a.low_quality:g}.")
say()
say("1. All libraries together")
say(f"   the unmapped end is read 2 in {(un.end == 2).sum():,} pairs ({100 * (un.end == 2).mean():.1f}%), read 1 in {(un.end == 1).sum():,}")
say("                     reads   mean base quality, median   of low quality, %   GC, %")
for name, g in (("unmapped ends", un), ("  that are read 1", un[un.end == 1]), ("  that are read 2", un[un.end == 2]), ("mapped ends", ma)):
    say(f"   {name:<17} {len(g):>9,} {g.quality.median():>27.1f} {100 * (g.quality < a.low_quality).mean():>19.1f} {g.gc.mean():>7.1f}")
say()
say("2. Per library")
say(f"   unmapped end is read 2, %:            {three('unmapped_end_is_read2_pct')}")
say(f"   unmapped ends, mean base quality:      {three('unmapped_quality_median')}")
say(f"   unmapped ends of low quality, %:       {three('unmapped_low_quality_pct')}")
say(f"   mapped ends, mean base quality:        {three('mapped_quality_median')}")
say(f"   mapped ends of low quality, %:         {three('mapped_low_quality_pct')}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
