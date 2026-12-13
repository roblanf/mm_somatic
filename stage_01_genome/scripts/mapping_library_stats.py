#!/usr/bin/env python
"""One row per library, and one per branch, of what the mapping gave.

Run by stage_01_genome/Snakefile. Every number comes from a file that the mapping rules wrote for
each library: samtools flagstat, samtools stats, samtools idxstats, the statistics of samtools
markdup, and mosdepth's depth in windows (all reads, and reads at mapping quality 30 or more).
Nothing here names a library, a sequence or a position.

THE WORDS
  read                 one read of a pair as it left stage 0 (trimmed). Supplementary alignments
                       (the second part of a read that maps in two parts) are not reads.
  part                 the prefix of a sequence name: a haplotype, an organelle, `una`, `phix`
  chromosome           a sequence of a haplotype whose name matches --chromosome-pattern
  single-copy depth    the median depth of the full windows (--window bases, no N) of the
                       chromosomes, per base that is not N. Duplicates are not counted and the
                       overlapping part of a pair is counted once (mosdepth).
  relative depth       depth divided by single-copy depth

COLUMNS OF --libraries-table (the --branches-table has the same, from the sums of the counts of a
branch's libraries; its depths are the sums of the libraries' depths)
  library, branch, runs
  reads                     reads in the CRAM file
  reads_from_stage_0        reads that stage 0 wrote for this library (2 x pairs_out of fastp)
  all_reads_kept            yes if the two are equal: mapping neither lost nor added a read
  mapped_pct                reads that are mapped, % of reads
  properly_paired_pct       reads in a proper pair (both mapped, facing each other, at a distance
                            that fits the library), % of reads
  unmapped_pct              reads that are not mapped, % of reads
  mate_unmapped_pct         mapped reads whose mate is not mapped, % of reads
  mate_elsewhere_pct        reads whose mate maps to another sequence, % of reads
  supplementary_per_100     supplementary alignments per 100 reads
  mapq0_pct                 mapped reads with mapping quality 0, % of mapped reads
  mapq_below_30_pct         reads with mapping quality below 30, % of the mapped reads that are
                            not duplicates (the MAPQ table of samtools stats)
  duplicate_pct             reads marked as duplicates, % of the reads that samtools markdup examined
  optical_duplicate_pct     of those, the ones within the optical distance on the flow cell, % of examined
  library_size_millions     samtools markdup's estimate of the number of distinct fragments in the library
  mismatch_pct              mismatches (NM) per 100 mapped bases: sequencing errors plus the true
                            differences between reads and reference
  insert_mean, insert_sd    distance between the outer ends of a pair, bases
  read_length_mean          bases
  <part>_reads_pct          alignments on that part, % of all alignments (samtools idxstats;
                            `chromosomes` and `unplaced` split each haplotype)
  single_copy_depth         see above; all reads
  single_copy_depth_mapq30  the same from reads at mapping quality 30 or more
  mapq30_depth_share        the second divided by the first
  <haplotype>_depth         median depth of that haplotype's full chromosome windows
  haplotype_ratio           first haplotype's depth divided by the second's
  <part>_relative_depth     mean depth of that part divided by single-copy depth, for the parts
                            that are not haplotypes (organelles, una, phix)
  not_in_assembly_pct       from stage 0 (Mash): % of the library's solid k-mers that are not in
                            the assembly, next to unmapped_pct (if --mash-classes is given)
  <part>_duplicate_pct      reads on that part marked as duplicates, % of its reads (the parts
  <part>_mapq30_pct         that are not haplotypes; if --other-counts-dir is given), and reads
                            there at mapping quality 30 or more
  mismatch_first_10, mismatch_middle_10, mismatch_last_10, mismatch_last_cycle
                            mismatches per 100 mapped reads at a read cycle (samtools stats
                            --ref-seq, both reads of a pair together): the mean of the first 10
                            cycles, of the 10 in the middle, of the last 10 before the last, and
                            the last cycle of the longest reads (if --cycles-dir is given). A read
                            that does not reach a cycle, by trimming, is not counted there; soft
                            clipped bases are, so the ends read slightly low.
"""
import argparse
import os

import numpy as np
import pandas as pd

from depth_lib import Windows, chromosome_test, read_depth_column, read_n_bed, read_windows, single_copy_depth

ap = argparse.ArgumentParser()
ap.add_argument("--libraries", required=True, help="config/libraries.tsv: one row per library per run")
ap.add_argument("--only", nargs="*", default=[], help="use these libraries only (for a reference that only some were mapped to)")
ap.add_argument("--not-used", default="", help="config/libraries_not_used.tsv: libraries that are reported here and left out of their branch")
ap.add_argument("--qc-dir", required=True, help="holds <library>.flagstat.txt, .stats.txt, .idxstats.txt, .markdup.txt and depth/<library>.Q{0,30}.regions.bed.gz")
ap.add_argument("--fai", required=True, help="index of the mapping reference")
ap.add_argument("--n-bed", required=True, nargs="+", help="the runs of N of the mapping reference")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--chromosome-pattern", required=True)
ap.add_argument("--window", required=True, type=int, help="windows of single-copy depth; a multiple of the depth files' window")
ap.add_argument("--fastp-summary", required=True, help="stage 0: one row per unit with pairs_out")
ap.add_argument("--mash-classes", default="", help="stage 0: one row per library with not_in_assembly_pct")
ap.add_argument("--other-counts-dir", default="", help="holds <library>.other_parts.tsv of rule other_parts_counts: sequence, reads, duplicates, reads at mapq 30+")
ap.add_argument("--cycles-dir", default="", help="holds <library>.cycles.txt of rule mismatches_by_cycle: the SN, RL and MPC lines of samtools stats --ref-seq")
ap.add_argument("--cycles-table", default="", help="output: mismatches per 100 mapped reads at every read cycle, one column per library")
ap.add_argument("--libraries-table", required=True)
ap.add_argument("--branches-table", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

is_chromosome = chromosome_test(a.chromosome_pattern)
fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
fai["part"] = fai.seq.str.split("_", n=1).str[0]
parts = list(dict.fromkeys(fai.part))
others = [p for p in parts if p not in a.haplotypes]
chroms = [s for s, p in zip(fai.seq, fai.part) if p in a.haplotypes and is_chromosome(s)]


def group(seq, part):
    """The group of a sequence in the read shares: chromosomes and unplaced contigs per haplotype."""
    if part in a.haplotypes:
        return f"{part}_{'chromosomes' if is_chromosome(seq) else 'unplaced'}"
    return part


fai["group"] = [group(s, p) for s, p in zip(fai.seq, fai.part)]
groups = list(dict.fromkeys(fai.group))
group_of = dict(zip(fai.seq, fai.group))

libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)      # "NA" is a library name
if "unit" not in libs:
    libs["unit"] = libs.library + "." + libs.run
if a.only:
    libs = libs[libs.library.isin(a.only)]
libraries = list(dict.fromkeys(libs.library))
branch_of = dict(zip(libs.library, libs.branch))
runs_of = libs.groupby("library", sort=False).run.agg("+".join).to_dict()
not_used = set()
if a.not_used:
    not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str).library) & set(libraries)
fastp = pd.read_csv(a.fastp_summary, sep="\t", keep_default_na=False, dtype={"library": str, "unit": str})
from_stage_0 = (2 * fastp.groupby("library").pairs_out.sum()).to_dict()


# ------------------------------------------------------------------------- counts per library
def read_flagstat(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            n, rest = line.split(" + ", 1)
            name = rest.split(" ", 1)[1].split("(")[0].strip()
            out.setdefault(name, int(n))                 # "with mate mapped to a different chr" comes twice; keep the first
    return out


def read_stats(path):
    sn, mapq = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("SN\t"):
                f = line.rstrip("\n").split("\t")
                sn[f[1].rstrip(":")] = float(f[2])
            elif line.startswith("MAPQ\t"):
                f = line.split("\t")
                mapq[int(f[1])] = int(f[2])
    return sn, mapq


def read_markdup(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if ":" in line and not line.startswith("COMMAND"):
                k, v = line.split(":", 1)
                out[k.strip()] = int(v)
    return out


def read_idxstats(path):
    t = pd.read_csv(path, sep="\t", header=None, names=["seq", "length", "mapped", "unmapped"], dtype={"seq": str})
    placed = t[t.seq != "*"]
    by = placed.groupby(placed.seq.map(group_of)).mapped.sum()
    return {g: int(by.get(g, 0)) for g in groups}


COUNTS = ["reads", "reads_from_stage_0", "mapped", "properly_paired", "unmapped", "mate_unmapped", "mate_elsewhere", "supplementary",
          "mapq0", "mapq_all", "mapq_below_30", "examined", "duplicates", "optical_duplicates", "bases_mapped", "mismatches",
          "insert_pairs", "insert_sum", "insert_sq", "length_sum"] + [f"{g}_alignments" for g in groups]
rows = []
for lib in libraries:
    fs = read_flagstat(f"{a.qc_dir}/{lib}.flagstat.txt")
    sn, mapq = read_stats(f"{a.qc_dir}/{lib}.stats.txt")
    md = read_markdup(f"{a.qc_dir}/{lib}.markdup.txt")
    ix = read_idxstats(f"{a.qc_dir}/{lib}.idxstats.txt")
    reads = int(sn["raw total sequences"])
    if reads != fs["primary"] or reads != md["READ"] - fs["supplementary"] - fs["secondary"]:
        raise SystemExit(f"{lib}: samtools stats, flagstat and markdup do not agree on the number of reads")
    pairs = sn["inward oriented pairs"] + sn["outward oriented pairs"] + sn["pairs with other orientation"]
    r = dict(library=lib, branch=branch_of[lib], runs=runs_of[lib], reads=reads, reads_from_stage_0=int(from_stage_0.get(lib, 0)),
             mapped=int(sn["reads mapped"]), properly_paired=int(sn["reads properly paired"]), unmapped=int(sn["reads unmapped"]),
             mate_unmapped=fs["singletons"], mate_elsewhere=fs["with mate mapped to a different chr"], supplementary=fs["supplementary"],
             mapq0=int(sn["reads MQ0"]), mapq_all=sum(mapq.values()), mapq_below_30=sum(v for k, v in mapq.items() if k < 30),
             examined=md["EXAMINED"], duplicates=md["DUPLICATE TOTAL"],
             optical_duplicates=md["DUPLICATE PAIR OPTICAL"] + md["DUPLICATE SINGLE OPTICAL"] + md.get("DUPLICATE NON PRIMARY OPTICAL", 0),
             library_size=md.get("ESTIMATED_LIBRARY_SIZE", 0),
             bases_mapped=int(sn["bases mapped (cigar)"]), mismatches=int(sn["mismatches"]),
             # the mean and the standard deviation of the insert size, as sums that can be added over libraries
             insert_pairs=pairs, insert_sum=sn["insert size average"] * pairs,
             insert_sq=(sn["insert size standard deviation"] ** 2 + sn["insert size average"] ** 2) * pairs,
             length_sum=sn["total length"])
    r.update({f"{g}_alignments": ix[g] for g in groups})
    rows.append(r)
counts = pd.DataFrame(rows)


# -------------------------------------------------------------------------------------- depth
first = f"{a.qc_dir}/depth/{libraries[0]}.Q0.regions.bed.gz"
win = Windows(read_windows(first), read_n_bed(a.n_bed))
big, to_big = win.join(a.window)
chrom_big = {h: [s for s in chroms if s.startswith(h + "_")] for h in a.haplotypes}
small_part = win.small.seq.str.split("_", n=1).str[0].to_numpy()


def depth_numbers(q0, q30):
    """The depth columns of one library, or of the sum of several, from depth per base that is not N."""
    b0, b30 = to_big(q0), to_big(q30)
    h, h30 = single_copy_depth(big, b0, chroms, a.window), single_copy_depth(big, b30, chroms, a.window)
    out = dict(single_copy_depth=h, single_copy_depth_mapq30=h30, mapq30_depth_share=h30 / h)
    for hp in a.haplotypes:
        out[f"{hp}_depth"] = single_copy_depth(big, b0, chrom_big[hp], a.window)
    out["haplotype_ratio"] = out[f"{a.haplotypes[0]}_depth"] / out[f"{a.haplotypes[1]}_depth"] if len(a.haplotypes) > 1 else np.nan
    for p in others:
        m = (small_part == p) & ~np.isnan(q0)
        out[f"{p}_relative_depth"] = float((q0[m] * win.acgt[m]).sum() / win.acgt[m].sum() / h) if win.acgt[m].sum() > 0 else np.nan
    return out


depth_rows, sums = [], {}
for lib in libraries:
    q0 = win.per_base(read_depth_column(f"{a.qc_dir}/depth/{lib}.Q0.regions.bed.gz", win.small))
    q30 = win.per_base(read_depth_column(f"{a.qc_dir}/depth/{lib}.Q30.regions.bed.gz", win.small))
    depth_rows.append(dict(library=lib, **depth_numbers(q0, q30)))
    b = branch_of[lib]
    if lib in not_used:                                # reported as a library, in no branch
        continue
    if b in sums:
        sums[b][0] += q0
        sums[b][1] += q30
    else:
        sums[b] = [q0.copy(), q30.copy()]
depth_lib = pd.DataFrame(depth_rows)
depth_branch = pd.DataFrame([dict(branch=b, **depth_numbers(*v)) for b, v in sums.items()])


# ------------------------------------------------------------------------------------- tables
def shares(c):
    """Percentages and means from a table of counts (one library per row, or one branch)."""
    t = pd.DataFrame(index=c.index)
    t["reads"] = c.reads
    t["reads_from_stage_0"] = c.reads_from_stage_0
    t["all_reads_kept"] = np.where(c.reads == c.reads_from_stage_0, "yes", "no")
    for col, num, den in (("mapped_pct", "mapped", "reads"), ("properly_paired_pct", "properly_paired", "reads"),
                          ("unmapped_pct", "unmapped", "reads"), ("mate_unmapped_pct", "mate_unmapped", "reads"),
                          ("mate_elsewhere_pct", "mate_elsewhere", "reads"), ("supplementary_per_100", "supplementary", "reads"),
                          ("mapq0_pct", "mapq0", "mapped"), ("mapq_below_30_pct", "mapq_below_30", "mapq_all"),
                          ("duplicate_pct", "duplicates", "examined"), ("optical_duplicate_pct", "optical_duplicates", "examined"),
                          ("mismatch_pct", "mismatches", "bases_mapped")):
        t[col] = 100 * c[num] / c[den]
    t["insert_mean"] = c.insert_sum / c.insert_pairs
    t["insert_sd"] = np.sqrt(c.insert_sq / c.insert_pairs - t.insert_mean ** 2)
    t["read_length_mean"] = c.length_sum / c.reads
    total = c[[f"{g}_alignments" for g in groups]].sum(axis=1)
    for g in groups:
        t[f"{g}_reads_pct"] = 100 * c[f"{g}_alignments"] / total
    return t


FORMATS = {"mapped_pct": 3, "properly_paired_pct": 3, "unmapped_pct": 3, "mate_unmapped_pct": 3, "mate_elsewhere_pct": 3,
           "supplementary_per_100": 3, "mapq0_pct": 3, "mapq_below_30_pct": 3, "duplicate_pct": 3, "optical_duplicate_pct": 4,
           "mismatch_pct": 4, "insert_mean": 1, "insert_sd": 1, "read_length_mean": 2, "library_size_millions": 1,
           "single_copy_depth": 2, "single_copy_depth_mapq30": 2, "mapq30_depth_share": 4, "haplotype_ratio": 4}


def write(t, path):
    t = t.copy()
    for c in t.columns:
        if t[c].dtype.kind == "f":
            d = FORMATS.get(c, 4 if c.endswith("_reads_pct") else 2 if c.endswith("_depth") else 3)
            t[c] = t[c].map(lambda v, d=d: "" if pd.isna(v) else f"{v:.{d}f}")
    t.to_csv(path, sep="\t", index=False)


lt = pd.concat([counts[["library", "branch", "runs"]], shares(counts)], axis=1)
lt.insert(3, "used", np.where(counts.library.isin(not_used), "no", "yes"))
lt.insert(lt.columns.get_loc("optical_duplicate_pct") + 1, "library_size_millions", counts.library_size / 1e6)
lt = lt.merge(depth_lib, on="library")
if a.mash_classes:
    mash = pd.read_csv(a.mash_classes, sep="\t", keep_default_na=False, dtype={"library": str})
    lt = lt.merge(mash[["library", "not_in_assembly_pct"]], on="library", how="left")
if a.other_counts_dir:
    part_of = dict(zip(fai.seq, fai.part))
    rows = []
    for lib in libraries:
        t = pd.read_csv(f"{a.other_counts_dir}/{lib}.other_parts.tsv", sep="\t", header=None, names=["seq", "reads", "duplicates", "mapq30"], dtype={"seq": str})
        g = t.groupby(t.seq.map(part_of))[["reads", "duplicates", "mapq30"]].sum()
        row = dict(library=lib)
        for p in others:
            n = g.reads.get(p, 0)
            row[f"{p}_duplicate_pct"] = 100 * g.duplicates.get(p, 0) / n if n else np.nan
            row[f"{p}_mapq30_pct"] = 100 * g.mapq30.get(p, 0) / n if n else np.nan
        rows.append(row)
    lt = lt.merge(pd.DataFrame(rows), on="library", how="left")
cycles = None
if a.cycles_dir:
    per, rows = {}, []
    for lib in libraries:
        sn, rl, mpc = {}, {}, {}
        with open(f"{a.cycles_dir}/{lib}.cycles.txt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] == "SN":
                    sn[f[1].rstrip(":")] = float(f[2])
                elif f[0] == "RL":
                    rl[int(f[1])] = int(f[2])
                elif f[0] == "MPC":
                    mpc[int(f[1])] = sum(int(x) for x in f[3:])          # f[2] is the number of N
        longest = max(rl)
        mapped_share = sn["reads mapped"] / sn["sequences"]
        reach = {c: sum(n for length, n in rl.items() if length >= c) * mapped_share for c in range(1, longest + 1)}
        rate = pd.Series({c: 100 * mpc.get(c, 0) / reach[c] for c in range(1, longest + 1) if reach[c] > 0})
        per[lib] = rate
        mid = longest // 2
        rows.append(dict(library=lib, mismatch_first_10=rate.loc[1:10].mean(), mismatch_middle_10=rate.loc[mid - 4:mid + 5].mean(),
                         mismatch_last_10=rate.loc[longest - 10:longest - 1].mean(), mismatch_last_cycle=rate.loc[longest]))
    lt = lt.merge(pd.DataFrame(rows), on="library", how="left")
    cycles = pd.DataFrame(per).rename_axis("cycle").reset_index()
    if a.cycles_table:
        cycles.to_csv(a.cycles_table, sep="\t", index=False, float_format="%.4f")
write(lt, a.libraries_table)

in_use = counts[~counts.library.isin(not_used)]
by_branch = in_use.groupby("branch", sort=False)[COUNTS].sum()
bt = shares(by_branch).reset_index()
bt.insert(1, "libraries", bt.branch.map(in_use.groupby("branch", sort=False).library.agg(" ".join)))
bt = bt.merge(depth_branch, on="branch")
write(bt, a.branches_table)


# ------------------------------------------------------------------------------------ summary
out = []


def say(text=""):
    out.append(text)


def spread(t, col, name, digits=2, unit=""):
    """One line: median, lowest and highest value of a column, with the libraries (or branches) that have them."""
    key = "library" if "library" in t else "branch"
    lo, hi = t.loc[t[col].idxmin()], t.loc[t[col].idxmax()]
    f = (lambda v: f"{v:,.0f}") if digits == 0 else (lambda v: f"{v:.{digits}f}")
    say(f"  {name:<46s} median {f(t[col].median())}{unit}; lowest {f(lo[col])}{unit} ({lo[key]}); highest {f(hi[col])}{unit} ({hi[key]})")


say(f"Mapping of {len(libraries)} libraries of {lt.branch.nunique()} branches: what each library gave")
say(f"  statistics from {a.qc_dir}; reference {a.fai} ({len(fai)} sequences, {fai.length.sum():,} bp)")
if not_used:
    say(f"  Not used (see {a.not_used}): {' '.join(sorted(not_used))}. Parts 1 to 4 count every mapped library; part 5 (branches) leaves these out.")
say()
say("1. Reads")
say(f"  Reads in the CRAM files: {lt.reads.sum():,} ({lt.reads.sum() // 2:,} pairs). Reads that stage 0 wrote: {lt.reads_from_stage_0.sum():,}.")
bad = lt[lt.all_reads_kept != "yes"]
say(f"  Libraries whose CRAM file holds exactly the reads of stage 0: {len(lt) - len(bad)} of {len(lt)}"
    + ("" if bad.empty else f" (not: {' '.join(bad.library)})"))
spread(lt, "reads", "reads per library", 0)
say()
say("2. Per library (median, lowest, highest)")
for col, name, d, u in (("mapped_pct", "mapped, % of reads", 2, "%"), ("properly_paired_pct", "properly paired, % of reads", 2, "%"),
                        ("unmapped_pct", "unmapped, % of reads", 2, "%"), ("mate_unmapped_pct", "mate unmapped, % of reads", 2, "%"),
                        ("mate_elsewhere_pct", "mate on another sequence, % of reads", 2, "%"),
                        ("supplementary_per_100", "supplementary alignments per 100 reads", 2, ""),
                        ("mapq0_pct", "mapping quality 0, % of mapped reads", 2, "%"),
                        ("mapq_below_30_pct", "mapping quality below 30, % of mapped reads", 2, "%"),
                        ("duplicate_pct", "duplicates, % of examined reads", 2, "%"),
                        ("optical_duplicate_pct", "optical duplicates, % of examined reads", 3, "%"),
                        ("library_size_millions", "estimated library size, million fragments", 0, ""),
                        ("mismatch_pct", "mismatches per 100 mapped bases", 3, ""),
                        ("insert_mean", "insert size, mean", 0, " bp"), ("insert_sd", "insert size, standard deviation", 0, " bp"),
                        ("read_length_mean", "read length, mean", 1, " bp"),
                        ("single_copy_depth", "single-copy depth, all reads", 2, "x"),
                        ("single_copy_depth_mapq30", "single-copy depth, mapping quality 30 or more", 2, "x"),
                        ("mapq30_depth_share", "the second divided by the first", 3, ""),
                        ("haplotype_ratio", f"depth of {a.haplotypes[0]} over {a.haplotypes[-1]} (chromosomes)", 3, "")):
    spread(lt, col, name, d, u)
say()
say("3. Where the alignments are (% of all alignments; median, lowest, highest library)")
for g in groups:
    spread(lt, f"{g}_reads_pct", g, 3, "%")
say()
say("4. Depth of the parts that are not haplotypes, relative to single-copy depth (duplicates not counted)")
for p in others:
    spread(lt, f"{p}_relative_depth", p, 2, "")
say()
say(f"5. Per branch (its libraries summed; {len(in_use)} libraries in use)")
say("  Libraries per branch: " + "  ".join(f"{b} {n}" for b, n in in_use.groupby("branch", sort=False).size().items()))
for col, name, d, u in (("reads", "reads", 0, ""), ("single_copy_depth", "single-copy depth, all reads", 2, "x"),
                        ("single_copy_depth_mapq30", "single-copy depth, mapping quality 30 or more", 2, "x"),
                        ("mapped_pct", "mapped, % of reads", 2, "%"), ("duplicate_pct", "duplicates, % of examined reads", 2, "%"),
                        ("mapq0_pct", "mapping quality 0, % of mapped reads", 2, "%"),
                        ("mismatch_pct", "mismatches per 100 mapped bases", 3, ""),
                        ("haplotype_ratio", f"depth of {a.haplotypes[0]} over {a.haplotypes[-1]} (chromosomes)", 3, "")):
    spread(bt, col, name, d, u)
say(f"  Sum of the branches' single-copy depth: {bt.single_copy_depth.sum():.1f}x on each haplotype.")
if a.mash_classes and lt.not_in_assembly_pct.notna().all() and len(lt) > 2:
    say()
    say("6. Unmapped reads next to stage 0's k-mers that are not in the assembly")
    r = np.corrcoef(lt.unmapped_pct, lt.not_in_assembly_pct.astype(float))[0, 1]
    rs = lt.unmapped_pct.rank().corr(lt.not_in_assembly_pct.astype(float).rank())
    say(f"  Correlation over the {len(lt)} libraries between unmapped_pct and not_in_assembly_pct: r = {r:.2f} (rank correlation {rs:.2f}).")
    top = lt.sort_values("unmapped_pct", ascending=False).head(8)
    say("  The libraries with most unmapped reads: " + "; ".join(f"{x.library} {x.unmapped_pct:.2f}% (k-mers {float(x.not_in_assembly_pct):.2f}%)" for x in top.itertuples()))
if a.other_counts_dir:
    say()
    say("7. Duplicates and mapping quality on the parts that are not haplotypes (% of the reads on that part)")
    for p in others:
        spread(lt, f"{p}_duplicate_pct", f"{p}: duplicates", 2, "%")
        spread(lt, f"{p}_mapq30_pct", f"{p}: mapping quality 30 or more", 1, "%")
if cycles is not None:
    say()
    say("8. Mismatches per 100 mapped reads at a read cycle (both reads of a pair together)")
    for col, name in (("mismatch_first_10", "first 10 cycles, mean"), ("mismatch_middle_10", "10 cycles in the middle, mean"),
                      ("mismatch_last_10", "last 10 cycles before the last, mean"), ("mismatch_last_cycle", "last cycle of the longest reads")):
        spread(lt, col, name, 3, "")
os.makedirs(os.path.dirname(a.summary) or ".", exist_ok=True)
with open(a.summary, "w") as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
