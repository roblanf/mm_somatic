#!/usr/bin/env python
"""Depth of all libraries on the masked reference: does the reference behave as the masking
forecast, and does any branch differ from the others?

Run by stage_01_genome/Snakefile. Input is mosdepth's depth in windows for every library (all
reads, and reads at mapping quality 30 or more), the runs of N of the mapping reference, and the
lists that scripts/decide_masks.py wrote from the probe libraries. Nothing here names a library,
a sequence or a position. Definitions are those of decide_masks.py (see scripts/depth_lib.py).

THE WORDS
  pooled             the depth of all libraries added up
  branch             the depth of a branch's libraries added up
  single-copy depth  the median depth of the full windows (--window bases, no N) of the
                     chromosomes; one value for the pool, one for each branch, one for each library
  relative depth     depth divided by the single-copy depth of the same pool, branch or library
  ratio to the others   a branch's relative depth in a window divided by the median of all
                     branches' relative depth in that window. 1 means: like the other branches.

THE FOUR CHECKS
  1  The stretches that stay. For every masked stretch, the copy that stays (`other_copy` of the
     masked table) should now carry the reads of both: relative depth near 1 (if the tree has the
     sequence once), and reads at mapping quality 30 or more, because they have one place left.
     Before masking, each copy had about half the depth at mapping quality 0: with
     --before-depth-dir the same stretches are measured in the probe libraries on the unmasked
     reference, for comparison.
  2  Runs of odd depth, measured. Rule E3 of decide_masks.py excluded runs of windows with odd
     depth from a forecast: the probe's depth with the reads of each masked stretch added to the
     stretch that stays. Here the same rule (same thresholds, the haplotypes' sequences only) is
     applied to the measured pooled depth, and the two lists are compared.
  3  Depth of every sequence in every branch, relative to that branch's single-copy depth.
  4  Stretches where one branch differs. In windows of --branch-window bases, a run of
     --branch-min-windows or more windows in which a branch's ratio to the others is below
     --branch-low or above --branch-high. A branch that has lost one haplotype's copy of a
     stretch in all its cells has ratio 0 there; a second copy gives 2. Windows where the median
     relative depth of the branches is below --run-none are skipped (nothing to compare).
     The three leaves of the branch are given too: a real difference shows in all of them.
     The haplotypes' sequences only (organelles and unassigned contigs differ between leaves for
     other reasons).
  5  Every leaf at the stretches of check 4. The runs of check 4 are merged into stretches; they
     are the places where the branches differ. For every library, its depth there relative to
     the median of the branches is compared with the median of the leaves of its own branch. A
     library "differs" at a stretch if the difference is more than --leaf-difference. A leaf
     that is what its label says agrees with its sister leaves at every stretch. For a library
     that differs, the branches that it agrees with at every stretch are listed.
  6  The same stretches in the small windows of --window, with a flank of one --branch-window on
     each side: the relative depth of every branch. For a branch with a run there, two numbers:
     the bases of single-copy depth that it has fewer or more than the median of the other
     branches (the sum over the windows inside the stretch of the difference times the window),
     and the windows where it has no reads (below --run-none) while the others have (--run-low
     or more).

OUTPUT
  --masked-check            one row per masked stretch: the stretch that stays, pooled
  --masked-check-branches   the same per branch
  --runs-table              the measured runs, with their overlap with the forecast and the exclusions
  --forecast-check          the forecast runs, with what was measured there
  --sequence-table          one row per sequence: relative depth, pooled and per branch
  --branch-runs             check 4, one row per run
  --leaf-table              check 5, one row per stretch, one column per library
  --leaf-check              check 5, one row per library
  --stretch-windows         check 6, one row per small window, one column per branch
  --windows                 pooled relative depth per window, for figures
  --branch-windows          ratio to the others per branch and window of --branch-window, for figures
  --summary                 every number
"""
import argparse
import warnings

import numpy as np
import pandas as pd

from depth_lib import Windows, chromosome_test, find_runs, read_depth_column, read_n_bed, read_windows, single_copy_depth

ap = argparse.ArgumentParser()
ap.add_argument("--libraries", required=True, help="config/libraries.tsv: one row per library per run")
ap.add_argument("--only", nargs="*", default=[], help="use these libraries only")
ap.add_argument("--not-used", default="", help="config/libraries_not_used.tsv: libraries left out of the pool and of their branch; check 5 still measures them")
ap.add_argument("--depth-dir", required=True, help="holds <library>.Q0.regions.bed.gz and <library>.Q30.regions.bed.gz")
ap.add_argument("--fai", required=True, help="index of the mapping reference")
ap.add_argument("--n-bed", required=True, nargs="+", help="the runs of N of the mapping reference")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--chromosome-pattern", required=True)
ap.add_argument("--masked-table", required=True, help="report_files/masked_regions.tsv")
ap.add_argument("--excluded-bed", required=True, help="report_files/excluded_regions.bed")
ap.add_argument("--forecast-runs", required=True, help="report_files/depth_runs.tsv: the runs forecast from the probe")
ap.add_argument("--before-depth-dir", default="", help="depth files of the probe libraries on the unmasked reference, for check 1")
ap.add_argument("--before-libraries", nargs="*", default=[], help="the probe libraries")
ap.add_argument("--before-n-bed", nargs="*", default=[], help="the runs of N of the unmasked reference")
ap.add_argument("--window", required=True, type=int)
ap.add_argument("--one-copy-below", required=True, type=float)
ap.add_argument("--run-none", required=True, type=float)
ap.add_argument("--run-low", required=True, type=float)
ap.add_argument("--run-high", required=True, type=float)
ap.add_argument("--run-smooth", required=True, type=int)
ap.add_argument("--run-min-bp", required=True, type=int)
ap.add_argument("--branch-window", required=True, type=int)
ap.add_argument("--branch-low", required=True, type=float)
ap.add_argument("--branch-high", required=True, type=float)
ap.add_argument("--branch-min-windows", required=True, type=int)
ap.add_argument("--leaf-difference", required=True, type=float)
for o in ("masked-check", "masked-check-branches", "runs-table", "forecast-check", "sequence-table", "branch-runs",
          "leaf-table", "leaf-check", "stretch-windows", "windows", "branch-windows", "summary"):
    ap.add_argument(f"--{o}", required=True)
ap.add_argument("--summarise-parts", nargs="*", default=[],
                help="parts of the reference (the prefix of a sequence name) with too many sequences to list one by one in "
                     "check 3 of the summary: one line per part instead. Every sequence is in --sequence-table")
a = ap.parse_args()

warnings.filterwarnings("ignore", message="All-NaN slice encountered")       # windows that no branch has a value for
out = []


def say(text=""):
    out.append(text)


def fmt(seq, s, e):
    return f"{seq}:{int(s):,}-{int(e):,}"


def read_intervals(path, cols=(0, 1, 2)):
    try:
        t = pd.read_csv(path, sep="\t", header=None, usecols=list(cols), names=["seq", "start", "end"], dtype={"seq": str}, comment="#")
    except pd.errors.EmptyDataError:
        return {}
    by = {}
    for r in t.itertuples():
        by.setdefault(r.seq, []).append((int(r.start), int(r.end)))
    return by


def overlap(by, seq, s, e):
    """Bases of [s, e) inside a set of intervals that do not overlap each other."""
    return sum(max(0, min(e, b) - max(s, x)) for x, b in by.get(seq, []))


# ---------------------------------------------------------------------- sequences, libraries
is_chromosome = chromosome_test(a.chromosome_pattern)
fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
fai["part"] = fai.seq.str.split("_", n=1).str[0]
chroms = [s for s, p in zip(fai.seq, fai.part) if p in a.haplotypes and is_chromosome(s)]
libs = pd.read_csv(a.libraries, sep="\t", keep_default_na=False, dtype=str)      # "NA" is a library name
if a.only:
    libs = libs[libs.library.isin(a.only)]
libraries = list(dict.fromkeys(libs.library))
branch_of = dict(zip(libs.library, libs.branch))
not_used = set()
if a.not_used:
    not_used = set(pd.read_csv(a.not_used, sep="\t", keep_default_na=False, dtype=str).library) & set(libraries)
in_use = [x for x in libraries if x not in not_used]
branches = list(dict.fromkeys(branch_of[x] for x in in_use))
leaves = {b: [x for x in in_use if branch_of[x] == b] for b in branches}

# ------------------------------------------------------------------------------------- depth
n_by_seq = read_n_bed(a.n_bed)
win = Windows(read_windows(f"{a.depth_dir}/{libraries[0]}.Q0.regions.bed.gz"), n_by_seq)
with_windows = set(win.small.seq)
missing = [s for s in fai.seq if s not in with_windows]
if missing:
    raise SystemExit(f"the depth files have no windows for {len(missing)} sequences of --fai (first: {missing[0]})")
seq_index = win.seq_index()
big, to_big = win.join(a.window)                    # windows of single-copy depth and of the runs
wide, to_wide = win.join(a.branch_window)           # windows of the comparison between branches

zero = np.zeros(len(win.small))
pool = {"q0": zero.copy(), "q30": zero.copy()}
by_branch = {b: {"q0": zero.copy(), "q30": zero.copy()} for b in branches}
lib_wide, lib_h = {}, {}
for lib in libraries:
    q0 = np.nan_to_num(read_depth_column(f"{a.depth_dir}/{lib}.Q0.regions.bed.gz", win.small).astype(float))
    q30 = np.nan_to_num(read_depth_column(f"{a.depth_dir}/{lib}.Q30.regions.bed.gz", win.small).astype(float))
    for target in ((pool, by_branch[branch_of[lib]]) if lib in in_use else ()):
        target["q0"] += q0
        target["q30"] += q30
    d = win.per_base(q0)
    lib_h[lib] = single_copy_depth(big, to_big(d), chroms, a.window)
    lib_wide[lib] = to_wide(d) / lib_h[lib]
pool_raw = pool["q0"].copy()                           # mosdepth's depth, N included: for the masked stretches themselves
for target in [pool] + list(by_branch.values()):       # depth per base that is not N
    target["q0"], target["q30"] = win.per_base(target["q0"]), win.per_base(target["q30"])
    target["big0"], target["big30"] = to_big(target["q0"]), to_big(target["q30"])
    target["h"] = single_copy_depth(big, target["big0"], chroms, a.window)
    target["h30"] = single_copy_depth(big, target["big30"], chroms, a.window)

say(f"Depth of {len(in_use)} libraries of {len(branches)} branches on the mapping reference ({a.fai})")
if not_used:
    say(f"  Not used (see {a.not_used}): {' '.join(sorted(not_used))}. Left out of the pool and of the branches in checks 1 to 4; measured in check 5.")
say(f"  Single-copy depth of the pool (median of the full {a.window:,} bp windows of the chromosomes): {pool['h']:.2f}x, "
    f"at mapping quality 30 or more {pool['h30']:.2f}x ({100 * pool['h30'] / pool['h']:.1f}%).")
hb = pd.Series({b: by_branch[b]["h"] for b in branches})
say(f"  Per branch: median {hb.median():.2f}x; lowest {hb.min():.2f}x ({hb.idxmin()}); highest {hb.max():.2f}x ({hb.idxmax()}).")
say("  " + "  ".join(f"{b} {v:.1f}" for b, v in hb.items()))


def rel(target, seq, s, e, q="q0"):
    """Mean depth of a stretch over the single-copy depth (all reads) of the pool or branch."""
    return win.mean(target[q], seq_index, seq, int(s), int(e)) / target["h"]


# -------------------------------------------------------------- 1. the stretches that stay
before = None
if a.before_depth_dir and a.before_libraries:
    # the probe libraries on the unmasked reference: same sequences and windows, other runs of N
    win0 = Windows(read_windows(f"{a.before_depth_dir}/{a.before_libraries[0]}.Q0.regions.bed.gz"), read_n_bed(a.before_n_bed))
    big0, to_big0 = win0.join(a.window)
    before = {"q0": np.zeros(len(win0.small)), "q30": np.zeros(len(win0.small))}
    for lib in a.before_libraries:
        for q, name in (("q0", "Q0"), ("q30", "Q30")):
            before[q] += read_depth_column(f"{a.before_depth_dir}/{lib}.{name}.regions.bed.gz", win0.small).astype(float)
    before["q0"], before["q30"] = win0.per_base(before["q0"]), win0.per_base(before["q30"])
    before["h"] = single_copy_depth(big0, to_big0(before["q0"]), chroms, a.window)
    before["index"] = win0.seq_index()
masks = pd.read_csv(a.masked_table, sep="\t", keep_default_na=False, dtype={"seq": str})
rows, rows_b = [], []
for m in masks.itertuples():
    seq, span = m.other_copy.rsplit(":", 1)
    s, e = (int(x) for x in span.split("-"))
    r0, r30 = rel(pool, seq, s, e), rel(pool, seq, s, e, "q30")
    per = {b: (rel(by_branch[b], seq, s, e), rel(by_branch[b], seq, s, e, "q30")) for b in branches}
    p0 = pd.Series({b: v[0] for b, v in per.items()})
    p30 = pd.Series({b: v[1] for b, v in per.items()})
    first = seq_index[m.seq]                           # the windows that lie wholly inside the masked stretch: all N, so no depth
    i, j = first + -(-int(m.start) // win.size), first + int(m.end) // win.size
    gone = float(pool_raw[i:j].mean()) / pool["h"] if j > i else np.nan
    b0 = b30 = np.nan
    if before is not None:
        b0 = win0.mean(before["q0"], before["index"], seq, s, e) / before["h"]
        b30 = win0.mean(before["q30"], before["index"], seq, s, e) / before["h"]
    rows.append(dict(mask=m.mask, rule=m.rule, masked_stretch=f"{m.seq}:{m.start}-{m.end}", stays=m.other_copy, stays_length_bp=e - s,
                     copies_in_tree_probe=m.copies_in_tree, before_relative_depth=round(b0, 3), before_relative_depth_mapq30=round(b30, 3),
                     relative_depth=round(r0, 3), relative_depth_mapq30=round(r30, 3),
                     mapq30_share=round(r30 / r0, 3) if r0 > 0 else np.nan,
                     lowest_branch=f"{p0.idxmin()} {p0.min():.2f}", highest_branch=f"{p0.idxmax()} {p0.max():.2f}",
                     lowest_branch_mapq30=f"{p30.idxmin()} {p30.min():.2f}",
                     verdict="one copy" if r0 < a.one_copy_below else "more than one copy",
                     relative_depth_on_masked_stretch=round(gone, 4)))
    for b in branches:
        rows_b.append(dict(mask=m.mask, branch=b, stays=m.other_copy, relative_depth=round(per[b][0], 3), relative_depth_mapq30=round(per[b][1], 3)))
mc = pd.DataFrame(rows)
mc.to_csv(a.masked_check, sep="\t", index=False)
pd.DataFrame(rows_b, columns=["mask", "branch", "stays", "relative_depth", "relative_depth_mapq30"]).to_csv(a.masked_check_branches, sep="\t", index=False)
say()
say(f"1. The stretches that stay ({len(mc)} masked stretches)")
if len(mc):
    say(f"  Genome-wide, depth at mapping quality 30 or more is {pool['h30'] / pool['h']:.3f} of the depth of all reads.")
    say(f"  Verdict `one copy` (pooled relative depth below {a.one_copy_below}): {(mc.verdict == 'one copy').sum()} of {len(mc)}.")
    if before is not None:
        say(f"  Before masking (probe libraries {' '.join(a.before_libraries)} on the unmasked reference): median relative depth {mc.before_relative_depth.median():.2f}, "
            f"range {mc.before_relative_depth.min():.2f}-{mc.before_relative_depth.max():.2f}; at mapping quality 30 or more: median "
            f"{mc.before_relative_depth_mapq30.median():.2f}, range {mc.before_relative_depth_mapq30.min():.2f}-{mc.before_relative_depth_mapq30.max():.2f}.")
    say(f"  Pooled relative depth: median {mc.relative_depth.median():.2f}, range {mc.relative_depth.min():.2f}-{mc.relative_depth.max():.2f}; "
        f"at mapping quality 30 or more: median {mc.relative_depth_mapq30.median():.2f}, range {mc.relative_depth_mapq30.min():.2f}-{mc.relative_depth_mapq30.max():.2f}.")
    for r in mc.itertuples():
        was = "" if before is None else f"before masking (probe) {r.before_relative_depth:.2f}, mapq30 {r.before_relative_depth_mapq30:.2f}; "
        say(f"    {r.mask} ({r.rule}) stays {r.stays} ({r.stays_length_bp:,} bp): {was}now {r.relative_depth:.2f}, mapq30 {r.relative_depth_mapq30:.2f} "
            f"(forecast {r.copies_in_tree_probe}); branches {r.lowest_branch} to {r.highest_branch}; relative depth on the masked stretch itself {r.relative_depth_on_masked_stretch}")

# ----------------------------------------------------------------- 2. runs of odd depth
relp = pool["big0"] / pool["h"]
relp30 = pool["big30"] / pool["h"]
bw = big.copy()
bw["relative_depth"], bw["relative_depth_mapq30"] = relp, relp30
bw.to_csv(a.windows, sep="\t", index=False, float_format="%.3f")


def classify(sm):
    return np.where(sm < a.run_none, "none", np.where(sm < a.run_low, "low", np.where(sm > a.run_high, "high", "ok")))


excluded = read_intervals(a.excluded_bed)
fc = pd.read_csv(a.forecast_runs, sep="\t", keep_default_na=False, dtype={"seq": str})
forecast = {}
for r in fc.itertuples():
    forecast.setdefault(r.seq, []).append((int(r.start), int(r.end)))
branch_rel = {b: by_branch[b]["big0"] / by_branch[b]["h"] for b in branches}
rows = []
nuclear = big.seq.str.split("_", n=1).str[0].isin(a.haplotypes).to_numpy()      # as in decide_masks.py: the haplotypes' sequences only
for seq, s, e, cls, i, j in find_runs(big, np.where(nuclear, relp, np.nan), a.run_smooth, a.run_min_bp, classify):
    med = {b: float(np.nanmedian(branch_rel[b][i:j + 1])) for b in branches}
    same = sum(1 for v in med.values() if classify(np.array([v]))[0] == cls)
    rows.append(dict(seq=seq, start=s, end=e, length_bp=e - s, depth=cls, relative_depth=round(float(np.nanmedian(relp[i:j + 1])), 2),
                     relative_depth_mapq30=round(float(np.nanmedian(relp30[i:j + 1])), 2),
                     branches_same_class=same, lowest_branch=round(min(med.values()), 2), highest_branch=round(max(med.values()), 2),
                     in_forecast_pct=round(100 * overlap(forecast, seq, s, e) / (e - s), 1),
                     excluded_pct=round(100 * overlap(excluded, seq, s, e) / (e - s), 1)))
runs = pd.DataFrame(rows, columns=["seq", "start", "end", "length_bp", "depth", "relative_depth", "relative_depth_mapq30", "branches_same_class",
                                   "lowest_branch", "highest_branch", "in_forecast_pct", "excluded_pct"])
runs.to_csv(a.runs_table, sep="\t", index=False)
measured = {}
for r in runs.itertuples():
    measured.setdefault(r.seq, []).append((r.start, r.end))
rows = []
for r in fc.itertuples():
    m0 = win.mean(pool["q0"], seq_index, r.seq, r.start, r.end) / pool["h"]
    rows.append(dict(seq=r.seq, start=r.start, end=r.end, length_bp=r.length_bp, depth_forecast=r.depth, relative_depth_forecast=r.relative_depth,
                     relative_depth_measured=round(m0, 2) if not np.isnan(m0) else "",
                     in_measured_run_pct=round(100 * overlap(measured, r.seq, r.start, r.end) / (r.end - r.start), 1)))
fcc = pd.DataFrame(rows, columns=["seq", "start", "end", "length_bp", "depth_forecast", "relative_depth_forecast", "relative_depth_measured", "in_measured_run_pct"])
fcc.to_csv(a.forecast_check, sep="\t", index=False)
say()
say(f"2. Runs of {a.run_min_bp:,} bp or more with odd depth, measured on the pool (thresholds of rule E3: none below {a.run_none}, low below {a.run_low}, "
    f"high above {a.run_high}; running median of {a.run_smooth} windows of {a.window:,} bp)")
say(f"  Measured: {len(runs)} runs, {int(runs.length_bp.sum()):,} bp. Forecast from the probe: {len(fc)} runs, {int(fc.length_bp.sum()):,} bp.")
for cls in ("none", "low", "high"):
    x, y = runs[runs.depth == cls], fc[fc.depth == cls]
    say(f"    {cls:5s} measured {len(x):3d} runs {int(x.length_bp.sum()):>10,} bp; forecast {len(y):3d} runs {int(y.length_bp.sum()):>10,} bp")
if len(runs):
    new = runs[runs.in_forecast_pct < 50]
    notex = runs[runs.excluded_pct < 100]
    say(f"  Measured runs that the forecast did not have (less than half inside a forecast run): {len(new)}, {int(new.length_bp.sum()):,} bp.")
    say(f"  Measured runs that are not wholly excluded: {len(notex)}; their bases outside the excluded stretches: "
        f"{int(sum(r.length_bp - overlap(excluded, r.seq, r.start, r.end) for r in notex.itertuples())):,} bp.")
    for r in new.itertuples():
        say(f"    new: {r.depth:5s} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp) relative depth {r.relative_depth} (mapq30 {r.relative_depth_mapq30}); "
            f"branches {r.lowest_branch}-{r.highest_branch}, {r.branches_same_class} of {len(branches)} in this class; excluded {r.excluded_pct}%")
if len(fcc):
    gone = fcc[fcc.in_measured_run_pct < 50]
    say(f"  Forecast runs that were not measured (less than half inside a measured run): {len(gone)}, {int(gone.length_bp.sum()):,} bp.")
    for r in gone.itertuples():
        say(f"    not measured: {r.depth_forecast:5s} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp) forecast {r.relative_depth_forecast}, measured {r.relative_depth_measured}")

# ------------------------------------------------------- 3. every sequence in every branch
rows = []
for r in fai.itertuples():
    acgt = r.length - overlap(n_by_seq, r.seq, 0, r.length)
    row = dict(seq=r.seq, length_bp=r.length, not_n_bp=acgt, chromosome="yes" if r.seq in chroms else "no",
               pooled=rel(pool, r.seq, 0, r.length), pooled_mapq30=rel(pool, r.seq, 0, r.length, "q30"))
    for b in branches:
        row[b] = rel(by_branch[b], r.seq, 0, r.length)
    rows.append(row)
st = pd.DataFrame(rows)
ratio = st[branches].div(st[branches].median(axis=1), axis=0)
st["lowest_ratio_to_others"] = [f"{ratio.loc[i].idxmin()} {ratio.loc[i].min():.3f}" if ratio.loc[i].notna().any() else "" for i in st.index]
st["highest_ratio_to_others"] = [f"{ratio.loc[i].idxmax()} {ratio.loc[i].max():.3f}" if ratio.loc[i].notna().any() else "" for i in st.index]
st.to_csv(a.sequence_table, sep="\t", index=False, float_format="%.3f")
say()
say("3. Mean relative depth of the sequences (each branch against its own single-copy depth)")
c = st[st.chromosome == "yes"]
rc = ratio.loc[c.index]
say(f"  Chromosomes ({len(c)}): pooled {c.pooled.min():.3f} to {c.pooled.max():.3f}. A branch's value over the median of the branches: "
    f"{np.nanmin(rc.to_numpy()):.3f} to {np.nanmax(rc.to_numpy()):.3f} over all chromosomes and branches.")
others = st[st.chromosome == "no"]
part_of = others.seq.str.split("_", n=1).str[0]
for r in others[~part_of.isin(a.summarise_parts)].itertuples():
    v = st.loc[r.Index, branches].astype(float)
    say(f"    {r.seq} ({r.length_bp:,} bp): pooled {r.pooled:.2f} (mapq30 {r.pooled_mapq30:.2f}); branches {v.min():.2f} ({v.idxmin()}) to {v.max():.2f} ({v.idxmax()})")
for part in a.summarise_parts:
    k = others[part_of == part]
    if not len(k):
        continue
    w = k.length_bp.to_numpy(dtype=float)

    def weighted(col):
        x = k[col].astype(float).to_numpy()
        ok = ~np.isnan(x)
        return float((x[ok] * w[ok]).sum() / w[ok].sum()) if ok.any() else np.nan

    per_branch = pd.Series({b: weighted(b) for b in branches})
    say(f"    {part}: {len(k):,} sequences ({int(w.sum()):,} bp), not listed one by one (every sequence is in the table of sequences). "
        f"Mean over their bases: pooled {weighted('pooled'):.3f} (mapq30 {weighted('pooled_mapq30'):.3f}); "
        f"branches {per_branch.min():.3f} ({per_branch.idxmin()}) to {per_branch.max():.3f} ({per_branch.idxmax()}). "
        f"Per sequence, pooled: median {k.pooled.astype(float).median():.2f}, highest {k.pooled.astype(float).max():.2f}")

# -------------------------------------------------------- 4. stretches where a branch differs
relw = np.vstack([to_wide(by_branch[b]["q0"]) / by_branch[b]["h"] for b in branches])
ref = np.nanmedian(relw, axis=0) if len(branches) > 1 else relw[0]
usable = ~np.isnan(ref) & (ref >= a.run_none)
ratio_w = np.where(usable, relw / np.where(usable, ref, 1), np.nan)
bwt = wide.copy()
bwt["median_relative_depth"] = ref
for k, b in enumerate(branches):
    bwt[b] = ratio_w[k]
bwt.to_csv(a.branch_windows, sep="\t", index=False, float_format="%.3f")
in_chrom = wide.seq.isin(chroms).to_numpy() & usable & (wide.acgt_share.to_numpy() == 1)
vals = ratio_w[:, in_chrom]


def classify_branch(sm):
    return np.where(sm < a.branch_low, "low", np.where(sm > a.branch_high, "high", "ok"))


rows = []
nuclear_w = wide.seq.str.split("_", n=1).str[0].isin(a.haplotypes).to_numpy()   # the haplotypes' sequences only, as in check 2
for k, b in enumerate(branches):
    for seq, s, e, cls, i, j in find_runs(wide, np.where(nuclear_w, ratio_w[k], np.nan), 1, a.branch_min_windows * a.branch_window, classify_branch):
        leaf = {x: float(np.nanmedian(lib_wide[x][i:j + 1] / ref[i:j + 1])) for x in leaves[b]}
        others = np.delete(ratio_w[:, i:j + 1], k, axis=0)
        rows.append(dict(branch=b, seq=seq, start=s, end=e, length_bp=e - s, depth=cls, ratio_to_others=round(float(np.nanmedian(ratio_w[k, i:j + 1])), 3),
                         leaves=" ".join(f"{x} {v:.2f}" for x, v in leaf.items()),
                         median_relative_depth=round(float(np.nanmedian(ref[i:j + 1])), 2),
                         other_branches_range=f"{np.nanmin(np.nanmedian(others, axis=1)):.2f}-{np.nanmax(np.nanmedian(others, axis=1)):.2f}" if len(others) else "",
                         excluded_pct=round(100 * overlap(excluded, seq, s, e) / (e - s), 1)))
br = pd.DataFrame(rows, columns=["branch", "seq", "start", "end", "length_bp", "depth", "ratio_to_others", "leaves", "median_relative_depth",
                                 "other_branches_range", "excluded_pct"])
br.to_csv(a.branch_runs, sep="\t", index=False)
say()
say(f"4. Stretches where one branch differs from the others (windows of {a.branch_window:,} bp; a run is {a.branch_min_windows} or more windows "
    f"with a ratio to the others below {a.branch_low} or above {a.branch_high})")
if len(branches) > 1 and vals.size:
    q = np.nanpercentile(vals, [0.01, 0.1, 1, 50, 99, 99.9, 99.99])
    say(f"  Full chromosome windows compared: {vals.shape[1]:,} per branch. Ratio to the others over all branches and windows: "
        f"standard deviation {np.nanstd(vals):.4f}; percentiles 0.01% {q[0]:.3f}, 0.1% {q[1]:.3f}, 1% {q[2]:.3f}, 50% {q[3]:.3f}, 99% {q[4]:.3f}, 99.9% {q[5]:.3f}, 99.99% {q[6]:.3f}.")
    sd = pd.Series({b: float(np.nanstd(vals[k])) for k, b in enumerate(branches)})
    say("  Standard deviation per branch: " + "  ".join(f"{b} {v:.4f}" for b, v in sd.items()))
    outside = ((vals < a.branch_low) | (vals > a.branch_high)).sum(axis=1)
    say("  Single windows outside the thresholds, per branch: " + "  ".join(f"{b} {int(v)}" for b, v in zip(branches, outside)))
say(f"  Runs: {len(br)}" + (f", {int(br.length_bp.sum()):,} bp, in {br.branch.nunique()} branches." if len(br) else "."))
for r in br.itertuples():
    say(f"    {r.branch} {r.depth:4s} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp): ratio {r.ratio_to_others}; leaves {r.leaves}; "
        f"median relative depth of the branches {r.median_relative_depth}; other branches {r.other_branches_range}; excluded {r.excluded_pct}%")

# ------------------------------------------------- 5. every leaf at the stretches of check 4
marks = []                                             # the runs of check 4, merged: [seq, start, end, branches with a run]
for r in br.sort_values(["seq", "start"]).itertuples():
    if marks and marks[-1][0] == r.seq and r.start <= marks[-1][2]:
        marks[-1][2] = max(marks[-1][2], r.end)
        marks[-1][3].add(r.branch)
    else:
        marks.append([r.seq, r.start, r.end, {r.branch}])
w_seq, w_start, w_end = wide.seq.to_numpy(), wide.start.to_numpy(), wide.end.to_numpy()
rows = []
for seq, s, e, which in marks:
    idx = np.flatnonzero((w_seq == seq) & (w_start >= s) & (w_end <= e))
    row = dict(stretch=fmt(seq, s, e), seq=seq, start=s, end=e, length_bp=e - s, branches_with_a_run=" ".join(b for b in branches if b in which),
               median_relative_depth=round(float(np.nanmedian(ref[idx])), 2))
    row.update({x: float(np.nanmedian(lib_wide[x][idx] / ref[idx])) for x in libraries})
    rows.append(row)
lf = pd.DataFrame(rows, columns=["stretch", "seq", "start", "end", "length_bp", "branches_with_a_run", "median_relative_depth"] + libraries)
lf.to_csv(a.leaf_table, sep="\t", index=False, float_format="%.3f")
bmed = pd.DataFrame({b: lf[leaves[b]].median(axis=1) for b in branches})          # per stretch, the median leaf of each branch
rows = []
for x in libraries:
    own = branch_of[x]
    d = (lf[x] - bmed[own]).abs()
    far = d > a.leaf_difference
    agree = [b for b in branches if b != own and len(lf) and ((lf[x] - bmed[b]).abs() <= a.leaf_difference).all()]
    rows.append(dict(library=x, branch=own, used="no" if x in not_used else "yes", leaves_of_branch=len(leaves[own]), stretches=len(lf), stretches_differing=int(far.sum()),
                     largest_difference=round(float(d.max()), 3) if len(lf) else np.nan,
                     at=lf.stretch[d.idxmax()] if len(lf) else "",
                     verdict="agrees with its branch" if not far.any() else "differs from its branch",
                     differs_at=" ".join(f"{lf.stretch[i]} ({lf[x][i]:.2f} against {bmed[own][i]:.2f})" for i in lf.index[far]),
                     other_branches_it_agrees_with=" ".join(agree) if far.any() else ""))
lc = pd.DataFrame(rows, columns=["library", "branch", "used", "leaves_of_branch", "stretches", "stretches_differing", "largest_difference", "at", "verdict",
                                 "differs_at", "other_branches_it_agrees_with"])
lc.to_csv(a.leaf_check, sep="\t", index=False)
say()
say(f"5. Every leaf at the stretches of check 4 ({len(lf)} stretches, {int(lf.length_bp.sum()) if len(lf) else 0:,} bp; a library differs at a stretch if its "
    f"ratio is more than {a.leaf_difference} from the median of the leaves in use of the branch on its label)")
if len(lf):
    ok = lc[lc.stretches_differing == 0]
    say(f"  Libraries that agree with their branch at every stretch: {len(ok)} of {len(lc)}; their largest difference: "
        f"median {ok.largest_difference.median():.3f}, highest {ok.largest_difference.max():.3f} ({ok.library[ok.largest_difference.idxmax()]})." if len(ok) else
        "  No library agrees with its branch at every stretch.")
    for r in lc[lc.stretches_differing > 0].itertuples():
        say(f"  {r.library} (branch {r.branch}{', not used' if r.used == 'no' else ''}) differs at {r.stretches_differing} of {r.stretches} stretches: {r.differs_at}. "
            f"Other branches it agrees with at every stretch: {r.other_branches_it_agrees_with or 'none'}.")

# --------------------------------------------- 6. the same stretches in the small windows
b_seq, b_start, b_end = big.seq.to_numpy(), big.start.to_numpy(), big.end.to_numpy()
rel_small = np.vstack([branch_rel[b] for b in branches])                 # branch x small window
rows, lines = [], []
for seq, s, e, which in marks:
    idx = np.flatnonzero((b_seq == seq) & (b_end > s - a.branch_window) & (b_start < e + a.branch_window))
    inside = (b_start[idx] >= s) & (b_end[idx] <= e)
    for i, ins in zip(idx, inside):
        rows.append(dict(stretch=fmt(seq, s, e), seq=seq, start=int(b_start[i]), end=int(b_end[i]), inside="yes" if ins else "no",
                         **{b: rel_small[k, i] for k, b in enumerate(branches)}))
    at = idx[inside]
    parts = []
    for k, b in enumerate(branches):
        if b not in which:
            continue
        others = np.nanmedian(np.delete(rel_small[:, at], k, axis=0), axis=0)
        diff = float(np.nansum((rel_small[k, at] - others) * (b_end[at] - b_start[at])))
        empty = at[(rel_small[k, at] < a.run_none) & (others >= a.run_low)]
        parts.append(f"{b} {diff:+,.0f} bp" + (f" (no reads in {len(empty)} windows, {int(b_start[empty].min()):,}-{int(b_end[empty].max()):,})" if len(empty) else ""))
    lines.append(f"  {fmt(seq, s, e)}: " + "; ".join(parts))
pd.DataFrame(rows, columns=["stretch", "seq", "start", "end", "inside"] + branches).to_csv(a.stretch_windows, sep="\t", index=False, float_format="%.3f")
say()
say(f"6. The stretches of check 4 in windows of {a.window:,} bp: bases of single-copy depth that a branch with a run has fewer (-) or more (+) than the median of the other branches")
for line in lines:
    say(line)

with open(a.summary, "w") as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
