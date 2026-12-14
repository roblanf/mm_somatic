#!/usr/bin/env python
"""Two rounds of mapping compared: the reference with decoys against the reference without.

Run by stage_01_genome/Snakefile (rule round_compare; with --only for a trial of a few libraries).
Every number comes from files that the mapping rules wrote for each library and each round
(samtools flagstat and idxstats, mosdepth's depth in windows at mapping quality 0 and 30 or more)
and from rule round_moved_summary (scripts/round_moved_library.py: the reads that are now on a
decoy, and where each was before). Nothing here names a library, a sequence or a position.

THE WORDS
  before, after        the round without decoys, and the round with them. The sequences of
                       `before` are the first sequences of `after`, unchanged.
  read                 one read of a pair; supplementary alignments are not reads
  on a decoy           primary alignment on a sequence whose name starts with --decoy-prefix
  was neither, was one_unmapped, was mapped (perfect, good, poor), split pair
                       as defined in scripts/round_moved_library.py
  chromosome           a sequence of a haplotype whose name matches --chromosome-pattern
  single-copy depth    the median depth of the full windows (--window bases, no N) of the
                       chromosomes, in the round before (scripts/depth_lib.py)
  change               depth after minus depth before in a window of the depth files, summed over
                       the libraries in use, divided by their summed single-copy depth. -0.05: the
                       window lost 5% of one copy's depth. `all reads` counts every read, `mapq30`
                       the reads at mapping quality 30 or more.

COLUMNS OF --libraries-table
  library, branch, used
  reads_before, reads_after, all_reads_kept    (yes if the two are equal)
  unmapped_before_pct, unmapped_after_pct      % of reads
  on_decoys, on_decoys_pct                     reads on a decoy after, and % of reads
  forecast_on_decoys                           what mapping the collected reads back to the decoy
                                               contigs gave (scripts/unmapped_contigs.py)
  was_neither, was_one_unmapped, was_mapped    the reads on decoys by where they were before
  was_perfect, was_good, was_poor              the reads that were mapped, by how well
  was_poor_part_good                           poor reads of which a part had mapped well (words:
                                               scripts/round_moved_library.py)
  was_poor_part_good_adapter                   of these, now on a decoy that holds adapter
  on_adapter_decoys, was_mapped_now_on_adapter reads on the decoys that hold adapter, and those of
                                               them that were mapped before
  was_mapped_per_million                       was_mapped per million reads of the library
  was_perfect_per_million
  split_pairs, split_pairs_both_mapq30_on_haplotypes
  depth_before, depth_after, depth_ratio       mean depth of the chromosomes, all reads
  depth30_before, depth30_after, depth30_ratio the same at mapping quality 30 or more

--windows-table: every window of the depth files, on a sequence of `before`, whose change is at
least the smallest of --thresholds in size (all reads or mapq30): sequence, start, end, depth
before (relative to single-copy depth), change_all, change_mapq30, and the reads that left the
window for a decoy (all given libraries; from rule round_moved_summary) with how many of them
were perfect.
--stretches-table: the windows at --stretch-threshold or beyond (a loss in all reads or in
mapq30), neighbours joined: sequence, start, end, windows, the mean changes, and how many of the
stretch's bases are already on --excluded (the list of stretches that are not used).
"""
import argparse
import gzip
import os
import re

import numpy as np
import pandas as pd

from depth_lib import Windows, chromosome_test, read_n_bed, single_copy_depth

ap = argparse.ArgumentParser()
ap.add_argument("--libraries", required=True)
ap.add_argument("--not-used", default="")
ap.add_argument("--only", nargs="*", default=[])
ap.add_argument("--qc-before", required=True)
ap.add_argument("--qc-after", required=True)
ap.add_argument("--fai-before", required=True)
ap.add_argument("--n-bed", required=True, help="the runs of N of the reference before")
ap.add_argument("--moved-dir", required=True, help="holds <library>.moved.tsv and <library>.left_windows.tsv.gz")
ap.add_argument("--contigs", required=True, help="contig table of the decoy assembly (unmapped_contigs.py)")
ap.add_argument("--reads-per-library", required=True, help="its reads per contig and library")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--chromosome-pattern", required=True)
ap.add_argument("--decoy-prefix", required=True)
ap.add_argument("--window", type=int, required=True, help="window for single-copy depth")
ap.add_argument("--thresholds", type=float, nargs="+", required=True)
ap.add_argument("--stretch-threshold", type=float, required=True)
ap.add_argument("--excluded", default="", help="BED file of the stretches that are not used")
ap.add_argument("--libraries-table", required=True)
ap.add_argument("--windows-table", required=True)
ap.add_argument("--stretches-table", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)
branch_of = libs.drop_duplicates("library").set_index("library")["branch"].to_dict()
libraries = sorted(branch_of)
if a.only:
    libraries = [l for l in libraries if l in set(a.only)]
not_used = set()
if a.not_used:
    not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str)["library"])
PRE = a.decoy_prefix + "_"


def flagstat(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            n, rest = line.split(" + ", 1)
            out[rest.split(" ", 1)[1].split("(")[0].strip()] = int(n)
    return out


# ------------------------------------------------------------------ windows of the reference before
fai = pd.read_csv(a.fai_before, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
first = pd.read_csv(os.path.join(a.qc_before, "depth", f"{libraries[0]}.Q0.regions.bed.gz"), sep="\t", header=None,
                    usecols=[0, 1, 2], names=["seq", "start", "end"], dtype={"seq": str})
W = Windows(first, read_n_bed([a.n_bed]))
n_win = len(first)
is_chr = chromosome_test(a.chromosome_pattern)
chromosomes = [s for s in fai.seq if s.split("_", 1)[0] in a.haplotypes and is_chr(s)]
on_chr = first.seq.isin(chromosomes).to_numpy()
big, to_big = W.join(a.window)


def depth(qc_dir, lib, q):
    """Depth per base that is not N of the windows of the reference before (the first rows of the file)."""
    x = pd.read_csv(os.path.join(qc_dir, "depth", f"{lib}.Q{q}.regions.bed.gz"), sep="\t", header=None,
                    names=["seq", "start", "end", "d"], dtype={"seq": str, "d": np.float64}, nrows=n_win)
    if len(x) != n_win or not ((x.start.to_numpy() == first.start.to_numpy()).all() and (x.seq.to_numpy() == first.seq.to_numpy()).all()):
        raise SystemExit(f"{qc_dir}, {lib}, Q{q}: the windows are not those of the reference before")
    return W.per_base(x.d.to_numpy())


def chr_mean(d):
    ok = on_chr & ~np.isnan(d)
    return float((d[ok] * W.acgt[ok]).sum() / W.acgt[ok].sum())


# ------------------------------------------------------------------ forecast from mapping back
contigs = pd.read_csv(a.contigs, sep="\t", usecols=["contig", "decoy"], dtype=str, keep_default_na=False)
per_lib = pd.read_csv(a.reads_per_library, sep="\t", index_col=0)
forecast = per_lib[(contigs.decoy == "yes").to_numpy()].sum()

# ------------------------------------------------------------------ per library
rows = []
pool = {k: np.zeros(n_win) for k in ("b0", "a0", "b30", "a30")}
pool_sc = 0.0
left = []
for lib in libraries:
    fb, fa_ = flagstat(os.path.join(a.qc_before, f"{lib}.flagstat.txt")), flagstat(os.path.join(a.qc_after, f"{lib}.flagstat.txt"))
    mv = pd.read_csv(os.path.join(a.moved_dir, f"{lib}.moved.tsv"), sep="\t").iloc[0]
    d = {k: depth(q_dir, lib, q) for k, q_dir, q in (("b0", a.qc_before, 0), ("a0", a.qc_after, 0), ("b30", a.qc_before, 30), ("a30", a.qc_after, 30))}
    sc = single_copy_depth(big, to_big(d["b0"]), chromosomes, a.window)
    if lib not in not_used:
        for k in pool:
            pool[k] += np.nan_to_num(d[k])
        pool_sc += sc
    lw = pd.read_csv(os.path.join(a.moved_dir, f"{lib}.left_windows.tsv.gz"), sep="\t", dtype={"seq": str})
    left.append(lw)
    reads = fb["primary"]
    rows.append(dict(
        library=lib, branch=branch_of[lib], used="no" if lib in not_used else "yes",
        reads_before=reads, reads_after=fa_["primary"], all_reads_kept="yes" if reads == fa_["primary"] else "NO",
        unmapped_before_pct=100 * (reads - fb["primary mapped"]) / reads,
        unmapped_after_pct=100 * (fa_["primary"] - fa_["primary mapped"]) / fa_["primary"],
        on_decoys=int(mv.on_decoys), on_decoys_pct=100 * mv.on_decoys / reads, forecast_on_decoys=int(forecast[lib]),
        was_neither=int(mv.was_neither), was_one_unmapped=int(mv.was_one_unmapped), was_mapped=int(mv.was_mapped),
        was_perfect=int(mv.was_perfect), was_good=int(mv.was_good), was_poor=int(mv.was_poor),
        was_poor_part_good=int(mv.was_poor_part_good), was_poor_part_good_adapter=int(mv.was_poor_part_good_adapter),
        on_adapter_decoys=int(mv.on_adapter_decoys), was_mapped_now_on_adapter=int(mv.was_mapped_now_on_adapter),
        was_mapped_per_million=1e6 * mv.was_mapped / reads, was_perfect_per_million=1e6 * mv.was_perfect / reads,
        split_pairs=int(mv.split_pairs), split_pairs_both_mapq30_on_haplotypes=int(mv.split_pairs_both_mapq30_on_haplotypes),
        single_copy_depth=sc,
        depth_before=chr_mean(d["b0"]), depth_after=chr_mean(d["a0"]),
        depth30_before=chr_mean(d["b30"]), depth30_after=chr_mean(d["a30"])))
T = pd.DataFrame(rows)
T["depth_ratio"] = T.depth_after / T.depth_before
T["depth30_ratio"] = T.depth30_after / T.depth30_before
front = [c for c in T.columns if c not in ("depth_ratio", "depth30_ratio", "depth30_before", "depth30_after")]
T = T[front + ["depth_ratio", "depth30_before", "depth30_after", "depth30_ratio"]]
T.to_csv(a.libraries_table, sep="\t", index=False, float_format="%.5f")

# ------------------------------------------------------------------ windows, pooled over the libraries in use
change_all = (pool["a0"] - pool["b0"]) / pool_sc
change_30 = (pool["a30"] - pool["b30"]) / pool_sc
change_all[~W.ok] = np.nan
change_30[~W.ok] = np.nan
left = pd.concat(left, ignore_index=True).groupby(["seq", "start"], as_index=False)[["reads", "perfect", "good", "poor"]].sum()
key_first = first.seq + "\t" + first.start.astype(str)
left_reads = (left.seq + "\t" + left.start.astype(str)).map(dict(zip(key_first, range(n_win))))
left = left[left_reads.notna()]
left_idx = left_reads.dropna().astype(int).to_numpy()
lr, lp = np.zeros(n_win, dtype=np.int64), np.zeros(n_win, dtype=np.int64)
lr[left_idx], lp[left_idx] = left.reads.to_numpy(), left.perfect.to_numpy()

t_min = min(a.thresholds)
show = (np.abs(np.nan_to_num(change_all)) >= t_min) | (np.abs(np.nan_to_num(change_30)) >= t_min)
WT = first[show].copy()
WT["depth_before"] = (pool["b0"] / pool_sc)[show]
WT["change_all"] = change_all[show]
WT["change_mapq30"] = change_30[show]
WT["reads_left_for_decoys"] = lr[show]
WT["of_them_perfect"] = lp[show]
with gzip.open(a.windows_table, "wt") as fh:
    WT.to_csv(fh, sep="\t", index=False, float_format="%.4f")

excluded = {}
if a.excluded:
    ex = pd.read_csv(a.excluded, sep="\t", header=None, usecols=[0, 1, 2], names=["seq", "start", "end"], dtype={"seq": str})
    excluded = {s: list(zip(g.start, g.end)) for s, g in ex.groupby("seq")}


def excluded_bp(seq, s, e):
    return sum(max(0, min(e, e0) - max(s, s0)) for s0, e0 in excluded.get(seq, []))


lost = (np.nan_to_num(change_all) <= -a.stretch_threshold) | (np.nan_to_num(change_30) <= -a.stretch_threshold)
stretches = []
seqs, starts, ends = first.seq.to_numpy(), first.start.to_numpy(), first.end.to_numpy()
idx = np.flatnonzero(lost)
i = 0
while i < len(idx):
    j = i
    while j + 1 < len(idx) and idx[j + 1] == idx[j] + 1 and seqs[idx[j + 1]] == seqs[idx[i]]:
        j += 1
    k = idx[i:j + 1]
    s, e = int(starts[k[0]]), int(ends[k[-1]])
    stretches.append(dict(seq=seqs[k[0]], start=s, end=e, windows=len(k), change_all=float(np.nanmean(change_all[k])),
                          change_mapq30=float(np.nanmean(change_30[k])), reads_left_for_decoys=int(lr[k].sum()),
                          of_them_perfect=int(lp[k].sum()), already_excluded_bp=excluded_bp(seqs[k[0]], s, e)))
    i = j + 1
S = pd.DataFrame(stretches, columns=["seq", "start", "end", "windows", "change_all", "change_mapq30", "reads_left_for_decoys",
                                     "of_them_perfect", "already_excluded_bp"])
S.to_csv(a.stretches_table, sep="\t", index=False, float_format="%.4f")

# ------------------------------------------------------------------ summary
L = []


def say(text=""):
    L.append(text)


used = T[T.used == "yes"]
say("Mapping with decoys against mapping without: summary")
say("====================================================")
say()
say(f"Libraries compared: {len(T)} ({len(used)} in use). Every read kept in both rounds: {(T.all_reads_kept == 'yes').sum()} of {len(T)}.")
say()
say("1. Reads (all compared libraries together)")
R = T.reads_before.sum()
unb = (T.unmapped_before_pct * T.reads_before / 100).sum()
una = (T.unmapped_after_pct * T.reads_after / 100).sum()
say(f"   reads                         {R:>14,}")
say(f"   not mapped before             {unb:>14,.0f}   {100 * unb / R:.3f}%")
say(f"   not mapped after              {una:>14,.0f}   {100 * una / R:.3f}%")
say(f"   on a decoy after              {T.on_decoys.sum():>14,}   {100 * T.on_decoys.sum() / R:.3f}%   (forecast from mapping back: {T.forecast_on_decoys.sum():,})")
say(f"     was not mapped, mate neither{T.was_neither.sum():>14,}")
say(f"     was not mapped, mate mapped {T.was_one_unmapped.sum():>14,}")
say(f"     was mapped                  {T.was_mapped.sum():>14,}   {1e6 * T.was_mapped.sum() / R:.1f} per million reads")
say(f"       perfect                   {T.was_perfect.sum():>14,}   {1e6 * T.was_perfect.sum() / R:.2f} per million reads")
say(f"       good                      {T.was_good.sum():>14,}")
say(f"       poor                      {T.was_poor.sum():>14,}")
say(f"         a part had mapped well  {T.was_poor_part_good.sum():>14,}   {1e6 * T.was_poor_part_good.sum() / R:.2f} per million reads; "
    f"now on a decoy that holds adapter: {T.was_poor_part_good_adapter.sum():,}")
most = T.loc[T.was_poor_part_good.idxmax()]
say(f"           most in {most.library}: {int(most.was_poor_part_good):,}; median of the libraries: {T.was_poor_part_good.median():.0f}")
say(f"   on the decoys that hold adapter: {T.on_adapter_decoys.sum():,} reads, of which {T.was_mapped_now_on_adapter.sum():,} were mapped before")
say(f"   split pairs after (one end on a decoy, the other on another sequence): {T.split_pairs.sum():,}; "
    f"both ends at mapping quality 30 or more and the other end on a haplotype: {T.split_pairs_both_mapq30_on_haplotypes.sum():,}")
say()
say("2. Per library (median, lowest, highest)")
for col, label, fmt in (("unmapped_before_pct", "not mapped before, %", "{:.3f}"), ("unmapped_after_pct", "not mapped after, %", "{:.3f}"),
                        ("on_decoys_pct", "on a decoy, %", "{:.3f}"), ("was_mapped_per_million", "was mapped, per million reads", "{:.1f}"),
                        ("was_perfect_per_million", "was perfect, per million reads", "{:.2f}"),
                        ("depth_ratio", "chromosome depth after / before, all reads", "{:.5f}"),
                        ("depth30_ratio", "the same at mapping quality 30 or more", "{:.5f}")):
    lo, hi = T.loc[T[col].idxmin()], T.loc[T[col].idxmax()]
    say(f"   {label:<45} {fmt.format(T[col].median())}   {fmt.format(lo[col])} ({lo.library})   {fmt.format(hi[col])} ({hi.library})")
ratio = T.on_decoys / T.forecast_on_decoys.where(T.forecast_on_decoys > 0)
say(f"   reads on decoys / forecast: median {ratio.median():.3f}, lowest {ratio.min():.3f}, highest {ratio.max():.3f}")
say()
say(f"3. Windows of the depth files on the chromosomes ({int(on_chr.sum()):,}; libraries in use together; change in units of single-copy depth)")
ca, c3 = change_all[on_chr & W.ok], change_30[on_chr & W.ok]
say(f"   windows with a value: {len(ca):,}")
for label, v in (("all reads", ca), ("mapq30", c3)):
    q = np.nanquantile(v, [0.0001, 0.001, 0.5, 0.999, 0.9999])
    say(f"   change, {label:<9} lowest {np.nanmin(v):+.4f}; 0.01% {q[0]:+.4f}; 0.1% {q[1]:+.4f}; median {q[2]:+.5f}; 99.9% {q[3]:+.4f}; 99.99% {q[4]:+.4f}; highest {np.nanmax(v):+.4f}")
say("   windows that lost or gained at least this much:")
say("     threshold    lost, all reads   lost, mapq30   gained, all reads   gained, mapq30")
for t in sorted(a.thresholds):
    say(f"     {t:<10g} {int((ca <= -t).sum()):>15,} {int((c3 <= -t).sum()):>14,} {int((ca >= t).sum()):>19,} {int((c3 >= t).sum()):>16,}")
say()
say(f"4. Stretches that lost {a.stretch_threshold:g} of single-copy depth or more (all reads or mapq30), neighbouring windows joined")
on_hap = S.seq.map(lambda s: s.split("_", 1)[0] in a.haplotypes) if len(S) else pd.Series(dtype=bool)
say(f"   stretches: {len(S):,} ({int((S.end - S.start).sum()) if len(S) else 0:,} bases); on the haplotypes: {int(on_hap.sum()) if len(S) else 0:,} "
    f"({int((S.end - S.start)[on_hap].sum()) if len(S) else 0:,} bases)")
if len(S) and a.excluded:
    h = S[on_hap]
    new = (h.end - h.start - h.already_excluded_bp).sum()
    say(f"   of the bases on the haplotypes, already on the list of stretches that are not used: {int(h.already_excluded_bp.sum()):,}; new: {int(new):,}")
if len(S):
    say("   the 20 with the largest loss:")
    S["worst"] = S[["change_all", "change_mapq30"]].min(axis=1)
    for r in S.sort_values("worst").head(20).itertuples():
        say(f"     {r.seq}\t{r.start:>11,}\t{r.end:>11,}\tall {r.change_all:+.3f}\tmapq30 {r.change_mapq30:+.3f}\treads that left for a decoy {r.reads_left_for_decoys:,} (perfect {r.of_them_perfect:,})")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
