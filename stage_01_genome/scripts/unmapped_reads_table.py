#!/usr/bin/env python
"""The reads that did not map: what was collected from every library, and where the mapped ends sit.

Run by stage_01_genome/Snakefile (rule unm_reads_table). Rule unm_collect wrote, for each library,
the read pairs in which at least one end did not map. Nothing here names a library, a sequence or
a position.

THE WORDS
  read            one read of a pair. Supplementary alignments are not reads.
  neither         a pair in which neither end mapped
  one             a pair in which one end mapped and the other did not
  mapped end      the read of a pair of class `one` that did map
  part            the prefix of a sequence name: a haplotype, an organelle, `una`, `phix`.
                  A haplotype is split into its chromosomes (--chromosome-pattern) and the rest.
  run of N        a gap of the assembly or a masked stretch (--n-bed)

COLUMNS OF --reads-table (one row per library)
  library, branch
  used                  no for a library in --not-used (its reads are collected like the others')
  reads                 reads in the CRAM file (samtools flagstat: primary)
  unmapped_reads        reads that did not map (primary minus primary mapped)
  unmapped_pct          % of reads
  neither_pairs         pairs in which neither end mapped
  neither_reads_pct     their reads (2 per pair), % of reads
  one_pairs             pairs in which one end mapped
  one_unmapped_pct      their unmapped reads (1 per pair), % of reads
  neither_share_pct     reads of class neither, % of the unmapped reads
  counts_agree          yes if all of these hold: 2 x neither_pairs + one_pairs = unmapped_reads;
                        one_pairs = the singletons of samtools flagstat; the collected file holds
                        as many mapped as unmapped ends of class one; and every FASTQ file holds
                        exactly these pairs, read 1 and read 2 alike

COLUMNS OF --ends-table (one row per part, all libraries together, and a row `all`)
  part
  mapped_reads          reads mapped to that part (samtools idxstats, which counts supplementary
                        alignments too)
  mapped_ends           mapped ends there
  ends_pct              % of all mapped ends
  ends_per_1000_mapped  mapped ends per 1,000 mapped reads: the same everywhere if the read that did
                        not map were simply a poor read
  mapq30_pct, mapq0_pct mapped ends at mapping quality 30 or more, and at 0, % of the part's ends
  near_n_pct            mapped ends within --near-n bases of a run of N, % of the part's ends
  near_n_expected_pct   % of the part's bases (N not counted) that lie within --near-n bases of a
                        run of N: what near_n_pct would be for ends spread evenly

--windows-table: for every window of --window bases with at least one mapped end: sequence, start,
mapped ends, and mapped ends at mapping quality 30 or more (all libraries together).
"""
import argparse
import gzip
import os
import re

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--libraries", required=True, help="config/libraries.tsv: one row per library per run")
ap.add_argument("--not-used", default="", help="config/libraries_not_used.tsv")
ap.add_argument("--qc-dir", required=True, help="holds <library>.flagstat.txt and <library>.idxstats.txt")
ap.add_argument("--reads-dir", required=True, help="holds <library>.counts.tsv and <library>.one_mapped_ends.tsv.gz")
ap.add_argument("--fai", required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--chromosome-pattern", required=True)
ap.add_argument("--near-n", type=int, required=True)
ap.add_argument("--window", type=int, required=True)
ap.add_argument("--reads-table", required=True)
ap.add_argument("--ends-table", required=True)
ap.add_argument("--windows-table", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)
branch_of = libs.drop_duplicates("library").set_index("library")["branch"]
libraries = sorted(branch_of.index)
not_used = set()
if a.not_used:
    not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str)["library"])

fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
length_of = dict(zip(fai.seq, fai.length))
chrom = re.compile(a.chromosome_pattern)


def part_of(seq):
    prefix, _, rest = seq.partition("_")
    if prefix in a.haplotypes:
        return f"{prefix}_chromosomes" if chrom.search(rest) else f"{prefix}_unplaced"
    return prefix


def flagstat(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            n, rest = line.split(" + ", 1)
            label = rest.split(" ", 1)[1].split("(")[0].strip()
            out[label] = int(n)
    return out


# ---------------------------------------------------------------------------- per library
rows = []
for lib in libraries:
    fs = flagstat(os.path.join(a.qc_dir, f"{lib}.flagstat.txt"))
    c = open(os.path.join(a.reads_dir, f"{lib}.counts.tsv")).read().split()
    if c[0] != lib:
        raise SystemExit(f"{lib}: counts file names {c[0]}")
    neither_reads, one_unmapped, one_mapped, n1, n2, o1, o2 = map(int, c[1:])
    reads, unmapped = fs["primary"], fs["primary"] - fs["primary mapped"]
    agree = (neither_reads + one_unmapped == unmapped and one_unmapped == fs["singletons"]
             and one_unmapped == one_mapped and neither_reads == 2 * n1 and n1 == n2
             and o1 == o2 == one_unmapped)
    rows.append(dict(library=lib, branch=branch_of[lib], used="no" if lib in not_used else "yes",
                     reads=reads, unmapped_reads=unmapped, unmapped_pct=100 * unmapped / reads,
                     neither_pairs=n1, neither_reads_pct=100 * neither_reads / reads,
                     one_pairs=o1, one_unmapped_pct=100 * one_unmapped / reads,
                     neither_share_pct=100 * neither_reads / unmapped if unmapped else np.nan,
                     counts_agree="yes" if agree else "NO"))
table = pd.DataFrame(rows)
table.to_csv(a.reads_table, sep="\t", index=False, float_format="%.3f")

# ---------------------------------------------------------------------------- runs of N
nbed = pd.read_csv(a.n_bed, sep="\t", header=None, names=["seq", "start", "end"], dtype={"seq": str})
n_by_seq = {s: (g.start.to_numpy(), g.end.to_numpy()) for s, g in nbed.sort_values(["seq", "start"]).groupby("seq")}


def near_n(seq, pos):
    """True for each position (counted from 0) within --near-n bases of a run of N of that sequence."""
    if seq not in n_by_seq:
        return np.zeros(len(pos), dtype=bool)
    s, e = n_by_seq[seq]
    i = np.searchsorted(s, pos, side="right")            # runs that start at or before pos: 0 .. i-1
    left = np.where(i > 0, pos - e[np.clip(i - 1, 0, None)], np.inf)        # distance past the end of the run before
    right = np.where(i < len(s), s[np.clip(i, None, len(s) - 1)] - pos, np.inf)   # distance to the next run
    return (left < a.near_n) | (right <= a.near_n)


def near_n_bases(seq):
    """Bases of a sequence, N not counted, that lie within --near-n bases of a run of N; and its bases that are not N."""
    L = length_of[seq]
    if seq not in n_by_seq:
        return 0, L
    s, e = n_by_seq[seq]
    lo, hi = np.clip(s - a.near_n, 0, None), np.clip(e + a.near_n, None, L)
    order = np.argsort(lo)
    lo, hi = lo[order], hi[order]
    total, cur_lo, cur_hi = 0, lo[0], hi[0]
    for b, t in zip(lo[1:], hi[1:]):
        if b <= cur_hi:
            cur_hi = max(cur_hi, t)
        else:
            total += cur_hi - cur_lo
            cur_lo, cur_hi = b, t
    total += cur_hi - cur_lo
    n = int((e - s).sum())
    return int(total - n), int(L - n)


# ---------------------------------------------------------------------------- mapped ends
mapped_reads = {}
for lib in libraries:
    idx = pd.read_csv(os.path.join(a.qc_dir, f"{lib}.idxstats.txt"), sep="\t", header=None,
                      names=["seq", "length", "mapped", "unmapped"], dtype={"seq": str})
    for s, m in zip(idx.seq, idx.mapped):
        if s != "*":
            mapped_reads[s] = mapped_reads.get(s, 0) + int(m)

per_seq = {}          # sequence -> [ends, mapq30, mapq0, near N]
windows = {}          # (sequence, window start) -> [ends, mapq30]
for lib in libraries:
    e = pd.read_csv(os.path.join(a.reads_dir, f"{lib}.one_mapped_ends.tsv.gz"), sep="\t", header=None,
                    names=["name", "read", "seq", "pos", "mapq"], usecols=["seq", "pos", "mapq"], dtype={"seq": str})
    for seq, g in e.groupby("seq", sort=False):
        pos = g.pos.to_numpy() - 1
        q = g.mapq.to_numpy()
        acc = per_seq.setdefault(seq, [0, 0, 0, 0])
        acc[0] += len(g)
        acc[1] += int((q >= 30).sum())
        acc[2] += int((q == 0).sum())
        acc[3] += int(near_n(seq, pos).sum())
        w = pos // a.window * a.window
        u, n = np.unique(w, return_counts=True)
        u30, n30 = np.unique(w[q >= 30], return_counts=True)
        d30 = dict(zip(u30, n30))
        for ws, k in zip(u, n):
            acc_w = windows.setdefault((seq, int(ws)), [0, 0])
            acc_w[0] += int(k)
            acc_w[1] += int(d30.get(ws, 0))

seq_rows = []
for seq in fai.seq:
    near_b, bases = near_n_bases(seq)
    ends, q30, q0, near = per_seq.get(seq, [0, 0, 0, 0])
    seq_rows.append(dict(part=part_of(seq), mapped_reads=mapped_reads.get(seq, 0), mapped_ends=ends, q30=q30, q0=q0,
                         near=near, near_bases=near_b, bases=bases))
by_part = pd.DataFrame(seq_rows).groupby("part", sort=False).sum()
by_part.loc["all"] = by_part.sum()
total_ends = by_part.loc["all", "mapped_ends"]
ends_table = pd.DataFrame(dict(
    part=by_part.index,
    mapped_reads=by_part.mapped_reads.astype(int).to_numpy(),
    mapped_ends=by_part.mapped_ends.astype(int).to_numpy(),
    ends_pct=(100 * by_part.mapped_ends / total_ends).to_numpy(),
    ends_per_1000_mapped=(1000 * by_part.mapped_ends / by_part.mapped_reads.where(by_part.mapped_reads > 0)).to_numpy(),
    mapq30_pct=(100 * by_part.q30 / by_part.mapped_ends.where(by_part.mapped_ends > 0)).to_numpy(),
    mapq0_pct=(100 * by_part.q0 / by_part.mapped_ends.where(by_part.mapped_ends > 0)).to_numpy(),
    near_n_pct=(100 * by_part.near / by_part.mapped_ends.where(by_part.mapped_ends > 0)).to_numpy(),
    near_n_expected_pct=(100 * by_part.near_bases / by_part.bases).to_numpy(),
))
ends_table.to_csv(a.ends_table, sep="\t", index=False, float_format="%.3f")

win = pd.DataFrame([(s, w, n, n30) for (s, w), (n, n30) in windows.items()], columns=["seq", "start", "mapped_ends", "mapped_ends_mapq30"])
order = {s: i for i, s in enumerate(fai.seq)}
win = win.assign(o=win.seq.map(order)).sort_values(["o", "start"]).drop(columns="o")
with gzip.open(a.windows_table, "wt") as fh:
    win.to_csv(fh, sep="\t", index=False)

# ---------------------------------------------------------------------------- summary
hap_win = win[win.seq.map(part_of).str.endswith("_chromosomes")]
n_windows_chr = sum(-(-length_of[s] // a.window) for s in fai.seq if part_of(s).endswith("_chromosomes"))
counts = np.sort(hap_win.mapped_ends.to_numpy())[::-1]
half = int(np.searchsorted(np.cumsum(counts), counts.sum() / 2) + 1) if len(counts) else 0
t = table
used = t[t.used == "yes"]
L = []
L.append("The reads that did not map: summary")
L.append("===================================")
L.append("")
L.append(f"Libraries: {len(t)} ({len(used)} in use). Counts agree with samtools flagstat and between the files in "
         f"{(t.counts_agree == 'yes').sum()} of {len(t)} libraries.")
L.append("")
L.append("1. What was collected (all libraries together)")
L.append(f"   reads                              {t.reads.sum():>14,}")
L.append(f"   reads that did not map             {t.unmapped_reads.sum():>14,}   {100 * t.unmapped_reads.sum() / t.reads.sum():.3f}% of reads")
L.append(f"   in pairs with neither end mapped   {2 * t.neither_pairs.sum():>14,}   {100 * 2 * t.neither_pairs.sum() / t.reads.sum():.3f}% of reads"
         f"   ({t.neither_pairs.sum():,} pairs)")
L.append(f"   with a mapped mate                 {t.one_pairs.sum():>14,}   {100 * t.one_pairs.sum() / t.reads.sum():.3f}% of reads"
         f"   ({t.one_pairs.sum():,} pairs)")
L.append("")
L.append("2. Per library, % of its reads (median, lowest, highest)")
for col, label in (("unmapped_pct", "did not map"), ("neither_reads_pct", "neither end mapped"), ("one_unmapped_pct", "mate mapped")):
    lo, hi = t.loc[t[col].idxmin()], t.loc[t[col].idxmax()]
    L.append(f"   {label:<20} {t[col].median():.3f}   {lo[col]:.3f} ({lo.library})   {hi[col]:.3f} ({hi.library})")
top = t.sort_values("neither_pairs", ascending=False).head(5)
L.append("   most pairs with neither end mapped: " + ", ".join(f"{r.library} {r.neither_pairs:,}" for r in top.itertuples()))
L.append(f"   the five together hold {100 * top.neither_pairs.sum() / t.neither_pairs.sum():.1f}% of all such pairs")
L.append("")
L.append(f"3. Where the mapped ends sit ({int(total_ends):,} mapped ends, all libraries together)")
L.append(ends_table.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
L.append("")
L.append(f"4. Windows of {a.window:,} bases on the chromosomes")
L.append(f"   windows with at least one mapped end: {len(hap_win):,} of {n_windows_chr:,}")
L.append(f"   half of the mapped ends on the chromosomes lie in the {half:,} windows with the most")
L.append("   the 15 windows with the most mapped ends (on any sequence):")
for r in win.sort_values("mapped_ends", ascending=False).head(15).itertuples():
    L.append(f"     {r.seq}\t{r.start:>11,}\t{r.mapped_ends:>7,}\tat mapping quality 30 or more: {r.mapped_ends_mapq30:,}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
