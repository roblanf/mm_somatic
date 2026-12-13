#!/usr/bin/env python
"""Where the duplicates come from, and how many read pairs sit in the wrong library.

Run by stage_01_genome/Snakefile on a sample of the read pairs of every library (rule
fragment_sample: read 1 of every proper pair on one sequence at mapping quality --min-mapq or
more whose leftmost position is a multiple of --sample-every, so that all pairs with the same
ends are sampled together). Nothing here names a library, a run or a sequence.

THE WORDS
  fragment      a read pair, as the stretch of the reference between its two outer ends:
                sequence, leftmost position and length
  same ends     two pairs of the same fragment. (Aligned ends are compared, not the ends before
                soft clipping that samtools markdup uses, so a few of its duplicates are missed.)
  same strand   two pairs with the same ends whose read 1 points the same way. The two are
                copies of one strand of one molecule: one molecule gave two clusters.
  both strands  two pairs with the same ends whose read 1 points opposite ways. These are the
                two strands of one double-stranded fragment of the library, each of which can
                seed a cluster of its own. Nothing was copied.
  unit          one library in one run
  by chance     two different molecules can have the same ends. How often is measured, not
                assumed: libraries that were never in a run together cannot share a molecule,
                so their rate of same ends per pair of pairs is the chance rate.
  nuclear only  Only pairs on the haplotypes' sequences (--haplotypes) are counted. Organelles
                and PhiX are covered hundreds of times, so that most of their pairs with the
                same ends are different molecules, and PhiX is in some runs only.

WHAT IS COUNTED
  1  Per library: pairs with the same ends, by strand; and for same-strand copies, where the two
     clusters were: in another run, in the same run in another lane, in the same lane on another
     tile, on the same tile within --optical-distance (what `samtools markdup -d` calls optical)
     or further apart. Next to it, what random placement over the run's lanes and tiles gives.
     Copies in another run existed before the runs were loaded (in the library tube). Two pairs
     drawn from the tube fall in different runs with probability 1 - sum(share of run ^ 2), so
         copies in the tube   = copies in another run / that probability
         copies made in a run = all same-strand copies - copies in the tube
     A library made without any copying step (PCR-free) has no copies in the tube.
  2  Between libraries: fragments (same ends, same strand) shared by units of two libraries,
     against the chance rate, in three kinds of pairs of units: same run; other run, but the two
     libraries share a run (they were pooled together); the two libraries share no run. The
     chance rate is taken from the last kind (from the second, if there is none of the last).
  3  From 2, the share of read pairs that sit in another library than their own (index
     misassignment), per run. Same-strand copies arise within a run (count 1), after the
     libraries were pooled, so a copy found in another library of the same run was assigned to
     the wrong library. If every pair moves to another library of its run with probability m,
     a within-unit copy pair is split over two libraries with probability 2m:
         m = excess shared pairs of the run / (2 x within-unit copy pairs of the run)
     where excess = shared - chance rate x pairs of pairs. With only some of a run's libraries
     in the data, the result is scaled by (libraries of the run - 1) / (libraries here - 1).
     Two chance rates are used, and both results are given. (a) The rate of count 2, from
     libraries that share no run: these libraries are in another pool, and libraries of one pool
     have more similar fragment lengths, so this rate is a little too low and m a little too
     high. (b) The rate between this run's units and the units of the same libraries in their
     other run: same pool, but a copy that was in the tube and was misassigned in one run counts
     here too, so this rate is a little too high and m a little too low. m lies between them.

OUTPUT
  --libraries-table   one row per library (count 1)
  --runs-table        one row per run (counts 2 and 3)
  --pairs-table       one row per pair of units of different libraries
  --summary           every number
"""
import argparse
import itertools

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--libraries", required=True, help="config/libraries.tsv: one row per library per run")
ap.add_argument("--only", nargs="*", default=[], help="use these libraries only")
ap.add_argument("--fragments-dir", required=True, help="holds <library>.tsv.gz of rule fragment_sample")
ap.add_argument("--haplotypes", required=True, nargs="+", help="only pairs on sequences with these prefixes are counted")
ap.add_argument("--sample-every", required=True, type=int)
ap.add_argument("--min-mapq", required=True, type=int)
ap.add_argument("--optical-distance", required=True, type=int)
ap.add_argument("--max-length", type=int, default=4095, help="longer fragments are left out (the key packs the length into 12 bits)")
for o in ("libraries-table", "runs-table", "pairs-table", "summary"):
    ap.add_argument(f"--{o}", required=True)
a = ap.parse_args()

out = []


def say(text=""):
    out.append(text)


libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)      # "NA" is a library name
if "unit" not in libs:
    libs["unit"] = libs.library + "." + libs.run
in_run = libs.groupby("run").library.nunique().to_dict()                         # libraries of each run, all of them
if a.only:
    libs = libs[libs.library.isin(a.only)]
libraries = list(dict.fromkeys(libs.library))
units = list(libs.unit)
unit_code = {u: i for i, u in enumerate(units)}
unit_lib = dict(zip(libs.unit, libs.library))
unit_run = dict(zip(libs.unit, libs.run))
COLS = ["seq", "left", "length", "strand", "dup", "unit", "lane", "tile", "x", "y"]
CLASSES = ["other run", "same run, other lane", "same lane, other tile", "same tile, further", "same tile, optical"]

seq_code = {}
keys, codes, n_unit = [], [], np.zeros(len(units), dtype=np.int64)
rows = []
for lib in libraries:
    t = pd.read_csv(f"{a.fragments_dir}/{lib}.tsv.gz", sep="\t", header=None, names=COLS,
                    dtype={"seq": str, "strand": str, "unit": str, "left": np.int64, "length": np.int64})
    t = t[(t.length > 0) & (t.length <= a.max_length) & t.seq.str.split("_", n=1).str[0].isin(a.haplotypes)].reset_index(drop=True)
    unknown = set(t.unit) - set(unit_code)
    if unknown:
        raise SystemExit(f"{lib}: read groups that are not units of --libraries: {sorted(unknown)[:3]}")
    for s in t.seq.unique():
        seq_code.setdefault(s, len(seq_code))
    # one number per fragment and strand: sequence, leftmost position, length, strand of read 1
    frag = (t.seq.map(seq_code).to_numpy(np.uint64) << np.uint64(44)) | (t.left.to_numpy(np.uint64) << np.uint64(13)) \
        | (t.length.to_numpy(np.uint64) << np.uint64(1))
    key = frag | (t.strand == "-").to_numpy(np.uint64)
    u = t.unit.map(unit_code).to_numpy(np.int16)
    keys.append(key)
    codes.append(u)
    n_unit += np.bincount(u, minlength=len(units))

    # ---- count 1: pairs with the same ends inside this library
    t["frag"], t["key"] = frag, key
    size = t.groupby("frag").strand.agg(["size", "nunique"])
    multi = size[size["size"] > 1]
    both = int((multi["size"] - 1)[multi["nunique"] > 1].sum())
    # fragments seen exactly twice, once on each strand: were the two pairs in the same run?
    two = t[t.frag.isin(multi.index[(multi["size"] == 2) & (multi["nunique"] == 2)])].sort_values("frag", kind="stable")
    both_other_run = int((two.unit.to_numpy()[0::2] != two.unit.to_numpy()[1::2]).sum())
    both_two = len(two) // 2
    share = t.unit.value_counts(normalize=True).to_numpy()
    other_run_if_in_tube = 1 - float((share ** 2).sum())          # two pairs drawn at random from the library fall in different runs
    t = t.sort_values(["key", "dup"], kind="stable")
    first = ~t.duplicated("key")
    lead = t[first].set_index("key")
    rest = t[~first]
    lead = lead.loc[rest.key]
    other_run = rest.unit.to_numpy() != lead.unit.to_numpy()
    other_lane = rest.lane.to_numpy() != lead.lane.to_numpy()
    other_tile = rest.tile.to_numpy() != lead.tile.to_numpy()
    dist = np.hypot(rest.x.to_numpy() - lead.x.to_numpy(), rest.y.to_numpy() - lead.y.to_numpy())
    cls = np.where(other_run, CLASSES[0], np.where(other_lane, CLASSES[1], np.where(other_tile, CLASSES[2],
                   np.where(dist > a.optical_distance, CLASSES[3], CLASSES[4]))))
    count = pd.Series(cls).value_counts()
    # random placement within a run: the share of pairs of clusters of one unit that fall in another
    # lane, on another tile of the same lane, or on the same tile, from the unit's own clusters
    exp_lane = exp_tile = exp_same = weight = 0.0
    for _, g in t.groupby("unit"):
        p_lane = g.lane.value_counts(normalize=True)
        p_tile = (g.lane.astype(str) + ":" + g.tile.astype(str)).value_counts(normalize=True)
        w = len(g) ** 2
        exp_lane += w * (1 - (p_lane ** 2).sum())
        exp_same += w * (p_tile ** 2).sum()
        exp_tile += w * ((p_lane ** 2).sum() - (p_tile ** 2).sum())
        weight += w
    same_run = int(count.reindex(CLASSES[1:]).fillna(0).sum())
    row = dict(library=lib, branch=libs.loc[libs.library == lib, "branch"].iloc[0], runs="+".join(libs.loc[libs.library == lib, "run"]),
               pairs_sampled=len(t), marked_duplicate_pct=100 * t.dup.mean(),
               same_ends_pairs=len(rest) + both, same_strand=len(rest), both_strands=both,
               same_strand_pct=100 * len(rest) / len(t), both_strands_pct=100 * both / len(t))
    for c in CLASSES:
        row[c.replace(", ", "_").replace(" ", "_")] = int(count.get(c, 0))
    in_tube = count.get(CLASSES[0], 0) / other_run_if_in_tube if other_run_if_in_tube > 0 else np.nan
    row.update(both_strands_other_run_pct=100 * both_other_run / max(both_two, 1),
               other_run_pct_if_in_tube=100 * other_run_if_in_tube,
               copies_in_tube_pct=100 * in_tube / len(t), copies_made_in_run_pct=100 * (len(rest) - in_tube) / len(t),
               other_run_pct_of_same_strand=100 * count.get(CLASSES[0], 0) / max(len(rest), 1),
               other_lane_pct_of_same_run=100 * count.get(CLASSES[1], 0) / max(same_run, 1),
               other_lane_pct_if_random=100 * exp_lane / weight,
               other_tile_pct_of_same_run=100 * count.get(CLASSES[2], 0) / max(same_run, 1),
               other_tile_pct_if_random=100 * exp_tile / weight,
               same_tile_pct_of_same_run=100 * (count.get(CLASSES[3], 0) + count.get(CLASSES[4], 0)) / max(same_run, 1),
               same_tile_pct_if_random=100 * exp_same / weight,
               optical_pct_of_same_strand=100 * count.get(CLASSES[4], 0) / max(len(rest), 1))
    rows.append(row)
lt = pd.DataFrame(rows)
lt.to_csv(a.libraries_table, sep="\t", index=False, float_format="%.3f")

# ---- count 2: fragments shared between units. Pairs of pairs with the same key, by the two units.
key = np.concatenate(keys)
code = np.concatenate(codes)
order = np.argsort(key, kind="stable")
key, code = key[order], code[order]
start = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
size = np.diff(np.r_[start, len(key)])
shared = np.zeros((len(units), len(units)), dtype=np.int64)       # [i, j] with i <= j
two = start[size == 2]
i, j = np.minimum(code[two], code[two + 1]), np.maximum(code[two], code[two + 1])
np.add.at(shared, (i, j), 1)
for s, n in zip(start[size > 2], size[size > 2]):
    for x, y in itertools.combinations(sorted(code[s:s + n]), 2):
        shared[x, y] += 1

runs_of = libs.groupby("library").run.agg(set).to_dict()
rows = []
for i, j in itertools.combinations(range(len(units)), 2):
    ui, uj = units[i], units[j]
    if unit_lib[ui] == unit_lib[uj]:
        continue
    kind = ("same run" if unit_run[ui] == unit_run[uj] else
            "other run, libraries share a run" if runs_of[unit_lib[ui]] & runs_of[unit_lib[uj]] else "libraries share no run")
    rows.append(dict(unit_a=ui, unit_b=uj, run_a=unit_run[ui], run_b=unit_run[uj], kind=kind,
                     pairs_a=int(n_unit[i]), pairs_b=int(n_unit[j]), shared=int(shared[i, j])))
pt = pd.DataFrame(rows, columns=["unit_a", "unit_b", "run_a", "run_b", "kind", "pairs_a", "pairs_b", "shared"])
pt["pairs_of_pairs"] = pt.pairs_a * pt.pairs_b
# the chance rate: libraries that were never in one run together cannot share a molecule. If there are
# none (few libraries), units of different runs are used instead.
apart = pt[pt.kind == "libraries share no run"]
chance_from = "libraries that share no run"
if apart.empty or apart.pairs_of_pairs.sum() == 0:
    apart, chance_from = pt[pt.kind == "other run, libraries share a run"], "units of different libraries in different runs"
chance = apart.shared.sum() / apart.pairs_of_pairs.sum() if len(apart) and apart.pairs_of_pairs.sum() else np.nan
pt["by_chance"] = pt.pairs_of_pairs * chance
pt.to_csv(a.pairs_table, sep="\t", index=False, float_format="%.2f")

# ---- count 3: per run
rows = []
for run in dict.fromkeys(libs.run):
    here = [u for u in units if unit_run[u] == run]
    within = int(sum(shared[unit_code[u], unit_code[u]] for u in here))
    x = pt[(pt.kind == "same run") & (pt.run_a == run)]
    s, c = int(x.shared.sum()), float(x.by_chance.sum())
    k, K = len(here), in_run[run]
    scale = (K - 1) / (k - 1) if k > 1 else np.nan
    m = (s - c) / (2 * within) * scale if within and k > 1 else np.nan
    y = pt[(pt.kind == "other run, libraries share a run") & ((pt.run_a == run) | (pt.run_b == run))]    # chance rate (b)
    c2 = float(x.pairs_of_pairs.sum() * y.shared.sum() / y.pairs_of_pairs.sum()) if len(y) and y.pairs_of_pairs.sum() else np.nan
    m2 = (s - c2) / (2 * within) * scale if within and k > 1 else np.nan
    sd = np.sqrt(s + c) / (2 * within) * scale if within and k > 1 else np.nan    # shared is a count; the chance rate is from a count of similar size
    rows.append(dict(run=run, libraries_in_run=K, libraries_here=k, pairs_sampled=int(sum(n_unit[unit_code[u]] for u in here)),
                     within_unit_copy_pairs=within, shared_between_libraries=s, by_chance=round(c, 1), excess=round(s - c, 1),
                     misassigned_pct=100 * m, misassigned_pct_sd=100 * sd,
                     by_chance_same_pool=round(c2, 1), misassigned_pct_same_pool=100 * m2))
rt = pd.DataFrame(rows)
rt.to_csv(a.runs_table, sep="\t", index=False, float_format="%.4f")

# ------------------------------------------------------------------------------------ summary
say(f"Duplicates of {len(libraries)} libraries ({len(units)} units): where they come from")
say(f"  Sample: read 1 of proper pairs on the sequences of {' and '.join(a.haplotypes)} at mapping quality {a.min_mapq} or more whose leftmost position is a multiple of {a.sample_every}; "
    f"{int(lt.pairs_sampled.sum()):,} pairs.")
say()
say("1. Pairs with the same ends inside a library")
tot = lt[["pairs_sampled", "same_strand", "both_strands"] + [c.replace(", ", "_").replace(" ", "_") for c in CLASSES]].sum()
say(f"  Same strand (copies of one strand of one molecule): {int(tot.same_strand):,} pairs beyond the first, {100 * tot.same_strand / tot.pairs_sampled:.2f}% of the sampled pairs "
    f"(per library {lt.same_strand_pct.min():.2f}% to {lt.same_strand_pct.max():.2f}%).")
say(f"  Both strands (the two strands of one fragment; nothing copied): {int(tot.both_strands):,}, {100 * tot.both_strands / tot.pairs_sampled:.2f}% "
    f"(per library {lt.both_strands_pct.min():.2f}% to {lt.both_strands_pct.max():.2f}%).")
say(f"  Marked as duplicates by samtools markdup: {lt.marked_duplicate_pct.min():.2f}% to {lt.marked_duplicate_pct.max():.2f}% of the sampled pairs per library.")
say("  Where the second cluster of a same-strand copy was:")
for c in CLASSES:
    n = int(tot[c.replace(", ", "_").replace(" ", "_")])
    say(f"    {c:24s} {n:>10,}  {100 * n / max(tot.same_strand, 1):6.2f}%")
say(f"  Of the copies within a run: other lane {lt.other_lane_pct_of_same_run.median():.1f}% (random placement gives {lt.other_lane_pct_if_random.median():.1f}%), "
    f"other tile of the same lane {lt.other_tile_pct_of_same_run.median():.1f}% ({lt.other_tile_pct_if_random.median():.1f}%), "
    f"same tile {lt.same_tile_pct_of_same_run.median():.2f}% ({lt.same_tile_pct_if_random.median():.2f}%). Medians over the libraries.")
say(f"  Copies in another run: {lt.other_run_pct_of_same_strand.min():.1f}% to {lt.other_run_pct_of_same_strand.max():.1f}% of a library's same-strand copies "
    f"(median {lt.other_run_pct_of_same_strand.median():.1f}%).")
say("  Before or after the runs were loaded? Two pairs of one library that were both in the tube before its runs were loaded fall in different runs "
    f"{lt.other_run_pct_if_in_tube.median():.1f}% of the time (from the share of the library's pairs in each run; median of the libraries).")
say(f"    Both-strand pairs in different runs: {lt.both_strands_other_run_pct.median():.1f}% (per library {lt.both_strands_other_run_pct.min():.1f}% to "
    f"{lt.both_strands_other_run_pct.max():.1f}%): the two strands of a fragment reached the runs independently.")
say(f"    Same-strand copies in different runs: {lt.other_run_pct_of_same_strand.median():.1f}%. So copies that were in the tube before the runs make up "
    f"{lt.copies_in_tube_pct.median():.2f}% of the sampled pairs (per library {lt.copies_in_tube_pct.min():.2f}% to {lt.copies_in_tube_pct.max():.2f}%), "
    f"and copies made within a run {lt.copies_made_in_run_pct.median():.2f}% ({lt.copies_made_in_run_pct.min():.2f}% to {lt.copies_made_in_run_pct.max():.2f}%).")
say("    A library made without any copying step has no same-strand copies in the tube. See the stage report for what this does and does not show.")
say()
say("2. Fragments shared between libraries (same ends, same strand)")
say(f"  Chance rate, from {chance_from}: {int(apart.shared.sum()):,} shared in {len(apart)} pairs of units "
    f"= {chance * 1e9:.4f} per billion pairs of pairs." if len(apart) else "  No pairs of units to take a chance rate from.")
for kind in ("same run", "other run, libraries share a run", "libraries share no run"):
    x = pt[pt.kind == kind]
    if len(x):
        say(f"    {kind:34s} {len(x):5d} pairs of units; shared {int(x.shared.sum()):>8,}; by chance {x.by_chance.sum():>10,.1f}; "
            f"ratio {x.shared.sum() / x.by_chance.sum():.2f}")
say()
say("3. Read pairs in the wrong library, per run (see the top of scripts/duplicate_origin.py for the reasoning)")
for r in rt.itertuples():
    say(f"  run {r.run}: {r.libraries_here} of {r.libraries_in_run} libraries; within-unit copy pairs {r.within_unit_copy_pairs:,}; shared between libraries {r.shared_between_libraries:,} "
        f"(by chance {r.by_chance}; by the chance rate of the same pool {r.by_chance_same_pool}); misassigned {r.misassigned_pct:.2f}% of pairs "
        f"(+- {r.misassigned_pct_sd:.2f}), or {r.misassigned_pct_same_pool:.2f}% with the chance rate of the same pool")
with open(a.summary, "w") as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
