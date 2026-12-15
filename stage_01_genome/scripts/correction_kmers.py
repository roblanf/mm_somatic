#!/usr/bin/env python3
"""The k-mers of the reads in the haplotypes, before and after the correction. Run by
stage_01_genome/Snakefile (rule cor_kmers).

A check that does not go through the mapping: the k-mers of the reads (all libraries in use,
added up) are looked up in the old and in the new reference. Only the haplotypes are in this
check (Merqury was run on them), so the changes in the organelles are not.

Words
  found          a k-mer of the reference is found if the reads have it at least `count` times
  quality value  from the share p of the k-mers of the reference that are not found:
                 error = 1 - (1 - p)^(1/k), QV = -10 log10(error)   (Merqury; its own number is
                 the one at count 1)
  low run        consecutive k-mers of the reference whose count in the reads is under the low
                 count of the k-mer check (config: kmers.low_count); scripts/kmer_low_runs.awk
                 lists the bases that each run covers and the lowest count in it
  low over a change, at count c
                 a low run whose lowest count is under c covers the change and the base on
                 either side of it, so that at least one of its k-mers reads across the change.
                 (The k-mer with the lowest count of the run need not be that one.) Before: in
                 the old reference, the bases that the change replaces. After: in the new
                 reference, the bases that replace them.

  --qv-table       per haplotype and count: k-mers, k-mers not found and the quality value,
                   before and after; and the low runs whose lowest count is under the count
  --changes-table  per kind of change and count: changes with a low run over them before only,
                   after only, both, neither. Runs of one base are split by their length in the
                   old reference (--run-lengths), because a k-mer of k bases sees less of the
                   sequence beside a longer run
  --after-table    one row per change that has a low run over it after the correction, at any of
                   the counts: per count, whether it has one before and after (1 or 0). These
                   are the changes that the k-mers do not support
"""
import argparse
import gzip
from collections import defaultdict

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--k", type=int, required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--vcf", required=True)
ap.add_argument("--moved", required=True, help="where every change is in the new reference (scripts/correction_check.py)")
for when in ("before", "after"):
    ap.add_argument(f"--{when}-qv", nargs="+", required=True, help="Merqury: <name>.<haplotype>.qv, in the order of --haplotypes")
    ap.add_argument(f"--{when}-counts", nargs="+", required=True, help="<haplotype>.read_counts.tsv, same order")
    ap.add_argument(f"--{when}-runs", nargs="+", required=True, help="<haplotype>.low_runs.bed, same order")
ap.add_argument("--counts", type=int, nargs="+", required=True)
ap.add_argument("--run-lengths", type=int, nargs="+", required=True)
ap.add_argument("--qv-table", required=True)
ap.add_argument("--changes-table", required=True)
ap.add_argument("--after-table", required=True)
a = ap.parse_args()
K, COUNTS = a.k, sorted(a.counts)


def load(qv_files, count_files, run_files):
    per_seq, counts, runs = {}, defaultdict(lambda: defaultdict(int)), defaultdict(list)
    for hap, path in zip(a.haplotypes, qv_files):
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            per_seq[f[0]] = (hap, int(f[2]), int(f[1]))            # haplotype, k-mers, k-mers that the reads do not have
    for path in count_files:
        for line in open(path):
            s, c, n = line.rstrip("\n").split("\t")
            counts[s][int(c)] += int(n)
    for path in run_files:
        for line in open(path):
            s, b, e, _, low = line.rstrip("\n").split("\t")
            runs[s].append((int(b), int(e), int(low)))
    return per_seq, counts, runs


def qv_of(not_found, total):
    err = 1 - (1 - not_found / total) ** (1 / K)
    return float("inf") if err <= 0 else -10 * np.log10(err)


DATA = {"before": load(a.before_qv, a.before_counts, a.before_runs), "after": load(a.after_qv, a.after_counts, a.after_runs)}
rows = []
for scope in ["both haplotypes"] + a.haplotypes:
    for c in COUNTS:
        row = dict(scope=scope, count=c)
        for when, (per_seq, counts, runs) in DATA.items():
            seqs = [s for s in per_seq if scope == "both haplotypes" or per_seq[s][0] == scope]
            total = sum(per_seq[s][1] for s in seqs)
            not_found = sum(per_seq[s][2] + sum(n for x, n in counts[s].items() if x < c) for s in seqs)
            row.update({f"kmers_{when}": total, f"kmers_not_found_{when}": not_found, f"qv_{when}": round(qv_of(not_found, total), 2),
                        f"low_runs_{when}": sum(1 for s in seqs for r in runs[s] if r[2] < c)})
        rows.append(row)
pd.DataFrame(rows)[["scope", "count"] + [f"{x}_{w}" for x in ("kmers", "kmers_not_found", "qv", "low_runs") for w in ("before", "after")]
                   ].to_csv(a.qv_table, sep="\t", index=False)


# ------------------------------------------------------------------------ a low run over each change
def cover_index(runs, c):
    """sequence -> starts of the runs whose lowest count is under c, and the furthest end of any run up to each."""
    index = {}
    for s, v in runs.items():
        v = sorted(r[:2] for r in v if r[2] < c)
        if v:
            index[s] = (np.array([r[0] for r in v]), np.maximum.accumulate(np.array([r[1] for r in v])))
    return index


def covered(index, seq, start, end):
    """Is the stretch start..end-1 inside one run? (A change longer than a k-mer: does a run touch it?)"""
    if seq not in index:
        return False
    starts, furthest = index[seq]
    if end - start > K:
        i = int(np.searchsorted(starts, end, side="left")) - 1
        return i >= 0 and furthest[i] > start
    i = int(np.searchsorted(starts, start, side="right")) - 1
    return i >= 0 and furthest[i] >= end


kinds = {}
with gzip.open(a.vcf, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        kind = info["KIND"].replace("_", " ")
        if kind == "run of one base":
            n, edges = int(info["COPIES"]), sorted(a.run_lengths)
            lo = max([e for e in edges if e <= n], default=None)
            hi = min([e for e in edges if e > n], default=None)
            kind += (f", under {hi} bases" if lo is None else f", {lo} bases or more" if hi is None
                     else f", {lo} bases" if hi == lo + 1 else f", {lo} to {hi - 1} bases")
        kinds[(f[0], int(f[1]), f[3], f[4])] = kind
M = pd.read_csv(a.moved, sep="\t")
in_check = set(DATA["before"][0])
tally = defaultdict(lambda: defaultdict(int))
order = []
flags = defaultdict(dict)                 # change -> count -> (low before, low after)
for c in COUNTS:
    before, after = cover_index(DATA["before"][2], c), cover_index(DATA["after"][2], c)
    for r in M.itertuples(index=False):
        if r.seq not in in_check:
            continue
        kind = kinds[(r.seq, r.pos, r.ref, r.alt)]
        if kind not in order:
            order.append(kind)
        if len(r.ref) == len(r.alt):
            old = (r.pos - 2, r.pos + 1)                          # the base, and one on either side
        else:
            old = (r.pos - 1, r.pos + len(r.ref))                 # the base before, the deleted bases, the base after
        new = (r.new_start - 1, r.new_end + 1)
        b, f_ = covered(before, r.seq, *old), covered(after, r.seq, *new)
        flags[(r.seq, r.pos, r.ref, r.alt, r.new_start)][c] = (int(b), int(f_))
        what = "low_before_and_after" if b and f_ else "low_before_only" if b else "low_after_only" if f_ else "low_neither"
        for name in (kind, "all changes in the haplotypes"):
            tally[(name, c)][what] += 1
            tally[(name, c)]["changes"] += 1
with open(a.after_table, "w") as out:
    out.write("seq\tpos\tref\talt\tposition_in_new_reference\tkind\t"
              + "\t".join(f"low_before_count_{c}\tlow_after_count_{c}" for c in COUNTS) + "\n")
    for (seq, pos, ref, alt, new_start), by_count in flags.items():
        if any(f_ for _, f_ in by_count.values()):
            out.write(f"{seq}\t{pos}\t{ref}\t{alt}\t{new_start + 1}\t{kinds[(seq, pos, ref, alt)]}\t"
                      + "\t".join(f"{by_count[c][0]}\t{by_count[c][1]}" for c in COUNTS) + "\n")
cols = ["changes", "low_before_only", "low_after_only", "low_before_and_after", "low_neither"]
with open(a.changes_table, "w") as out:
    out.write("kind\tcount\t" + "\t".join(cols) + "\n")
    for name in ["all changes in the haplotypes"] + sorted(order):
        for c in COUNTS:
            out.write(f"{name}\t{c}\t" + "\t".join(str(tally[(name, c)][x]) for x in cols) + "\n")
print(open(a.qv_table).read())
print(open(a.changes_table).read())
