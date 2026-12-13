#!/usr/bin/env python
"""Decide which stretches of the reference are masked and which are excluded from calling.

Run by stage_01_genome/Snakefile (rule copies_decide). Every input is made by that workflow, and
every threshold comes from the `copies` section of stage_01_genome/config.yaml. Nothing in this
script names a sequence or a position: with another genome it gives that genome's lists.

THE PROBLEM
  A read is placed where it matches the reference best. That is only safe where the reference
  holds each stretch of the tree's genome exactly once. It goes wrong in two ways:
    too many   the reference holds twice what the tree has once (one place was assembled twice).
               The reads have two equally good places, each copy gets half of them at mapping
               quality 0, and neither copy can be called.
    too few    the reference holds once what the tree has twice. The reads of two places pile up
               on one, and their differences look like variants.

THE EVIDENCE
  pieces       stretches between gaps that repeat another place  (scripts/copies_candidates.py)
  pairs        two stretches joined by a near-identical alignment (scripts/copies_candidates.py)
  duplicates   the contigs that stage 1 left out of the reference, and the stretch that each one
               repeats                                            (scripts/find_duplicates.py)
  depth        read depth of the probe libraries on the unmasked reference, in the small windows
               of rule depth (1 kb), so that a stretch of 20 kb is measured without its flanks

THE WORDS
  single-copy depth   The median depth of the windows of the chromosomes (--window bases each),
                      all reads, the probe libraries summed. Bases that are N do not count.
  relative depth      Depth divided by single-copy depth.
  copies in the tree  For a stretch that the reference holds k times:
                        k x (mean depth over the k copies together) / single-copy depth.
                      A pair has k = 2. The stretch that a left-out duplicate repeats has k = 1.
                      `one copy` is below --one-copy-below, `two copies` is --two-copies-from or
                      more, and `unclear` lies between.
  touches a gap or a sequence end   The stretch starts or ends within --gap-touch-bp of a gap or
                      of an end of its sequence.

THE RULES FOR MASKING
  A masked stretch is replaced by N in the mapping reference. Every coordinate stays as it is.
  Masking is for the case `too many`, and only where taking one copy away leaves the tree's one
  copy with one place in the reference. Applied in this order:

  M1  A duplicate piece is masked. A piece is a duplicate by alignment alone (the rule is in
      copies_candidates.py). Depth is not asked, as for the contigs outside the chromosomes: a
      small piece that scaffolding put into a chromosome, and whose sequence the reference
      already has, goes. Pieces are taken from the shortest to the longest, and a piece is not
      masked if more than --max-other-masked-pct of the stretch it repeats is already masked.
      So of two pieces that repeat each other the longer one stays.

  M2  One copy of a pair is masked if all of these hold:
        a  the pair is at least --pair-min-bp long and differs at --pair-max-divergence percent
           of its positions at most;
        b  depth gives `one copy` for the two stretches together;
        c  the two stretches do not overlap each other (overlapping copies are an array of
           repeats, where taking one copy away does not leave one clean place);
        d  the reference holds the sequence exactly twice: no other pair has a stretch that
           covers half or more of either stretch (three or more places are a family of repeats,
           and two stretches cannot say how many of them the tree has);
        e  at least one of the two stretches touches a gap or a sequence end. A copy that the
           assembly made by mistake starts or ends at a join. Where neither stretch does,
           nothing says which copy is the mistake, and both are excluded instead;
        f  no part of the copy that stays is already masked.
      Which copy is masked:
        1  the one that touches a gap or a sequence end, if only one of them does;
        2  if both do, the one on an unplaced contig, if only one of them is (chromosomes stay whole);
        3  else the one that comes later in the reference.
      Pairs are taken from the longest to the shortest. A pair of which one stretch is already
      masked for at least 90% is settled and needs nothing more.

  Here depth is asked, unlike in M1: these stretches lie inside long contigs, which are trusted
  until the reads say otherwise. Where depth gives two copies, both are real and both stay.

THE RULES FOR EXCLUSION
  An excluded stretch stays in the reference, so that its reads have a place to map, but is
  listed as not to be used for calling. Anything that is even mildly suspect goes here.

  E1  Both stretches of every pair (thresholds as in M2 a) that masking did not settle, whatever
      the reason: the tree has both copies, depth is unclear, the copies overlap, the reference
      has more than two places, no stretch touches a gap or a sequence end, or the copy that would
      stay is partly masked. Reads cannot be told apart between two near-identical places.
  E2  A stretch where the reference has fewer copies than the tree: the stretch that a left-out
      duplicate contig or a masked piece repeats, if depth does not give `one copy` there.
  E3  A run of windows (--window bases each) of --run-min-bp or more whose relative depth (running
      median of --run-smooth windows) is below --run-low or above --run-high. This is the net for what the
      alignments miss. It uses the depth expected after masking: the reads of every masked
      stretch are added to the stretch that stays, spread evenly over it. This is a forecast.
      The mapping of all libraries to the masked reference measures it. Windows that are N for more than half are
      skipped. Class `none` is below --run-none, `low` below --run-low, `high` above --run-high.

  Excluded stretches are given without the parts that are masked.

OUTPUT
  --masked-table / --masked-bed       one row per masking decision / the masked bases, merged
  --excluded-table / --excluded-bed   one row per exclusion and rule / the excluded bases, merged
  --pairs-table, --pieces-table, --duplicates-table, --runs-table   the evidence with depth and decision
  --windows                           depth per window, for the figures
  --summary                           every number, and what other thresholds would give

Columns of --masked-table:
  mask                    M01, M02, ... in the order of the reference
  seq, start, end, length_bp   the masked stretch (start counted from 0, end not included)
  rule                    M1 or M2
  other_copy              the stretch that stays and gets the reads
  divergence_pct          differing positions between the two, each insertion or deletion counted once
  differing_bases         mismatches plus every inserted and deleted base
  copies_in_tree          from depth, for the two stretches together
  choice                  for M2: why this copy and not the other
  reason                  the decision in words
Columns of --excluded-table:
  seq, start, end, length_bp, rule (E1, E2 or E3), copies_in_tree or relative depth, reason
Columns of --pairs-table: pair (P01, ...), kind, arrangement, the two stretches (a_, b_), strand,
  length_bp (of stretch A), divergence_pct, differing_bases, a_touches and b_touches (gap, sequence end
  or no), other_places (pairs that give either stretch a third place),
  a_relative_depth, b_relative_depth, copies_in_tree, copies_in_tree_mapq30 (the same from reads
  at mapping quality 30 or more), verdict (one copy, unclear, two copies), decision
Columns of --pieces-table: those of copies_candidates.py, then relative_depth (of the piece),
  copies_in_tree (piece and other stretch together), verdict, decision
Columns of --duplicates-table: contig, set, length_bp, other_sequence, start, end, identity_pct,
  relative_depth and relative_depth_mapq30 of that stretch, copies_in_tree, verdict, decision
Columns of --runs-table: seq, start, end, length_bp, depth (none, low, high), relative_depth
  (median of the run's windows, expected after masking), relative_depth_mapq30 (the same, measured,
  from reads at mapping quality 30 or more), also_in (E1 or E2, if at least a fifth of the run lies
  in such a stretch)
"""
import argparse
import re

import numpy as np
import pandas as pd

from copies_lib import Depth, IntervalSet, fmt, merge, read_bed, read_depth, read_fai

ap = argparse.ArgumentParser()
ap.add_argument("--fai", required=True, help="index of the nuclear sequences, in the order of the reference")
ap.add_argument("--chromosome-pattern", required=True, help="a sequence is a chromosome if its name, without the haplotype prefix, matches")
ap.add_argument("--gaps", required=True)
ap.add_argument("--pairs", required=True)
ap.add_argument("--pieces", required=True)
ap.add_argument("--divergence", required=True)
ap.add_argument("--duplicate-contigs", required=True)
ap.add_argument("--depth-q0", required=True, nargs="+")
ap.add_argument("--depth-q30", required=True, nargs="+")
ap.add_argument("--probe", required=True, nargs="+", help="names of the probe libraries, for the summary")
ap.add_argument("--flagstat", nargs="*", default=[], help="samtools flagstat of each probe library on the unmasked reference, in the order of --probe")
ap.add_argument("--window", required=True, type=int, help="windows of the run scan and of single-copy depth; a multiple of the depth files' window")
ap.add_argument("--pair-min-bp", required=True, type=int)
ap.add_argument("--pair-max-divergence", required=True, type=float)
ap.add_argument("--gap-touch-bp", required=True, type=int)
ap.add_argument("--max-other-masked-pct", required=True, type=float)
ap.add_argument("--one-copy-below", required=True, type=float)
ap.add_argument("--two-copies-from", required=True, type=float)
ap.add_argument("--run-none", required=True, type=float)
ap.add_argument("--run-low", required=True, type=float)
ap.add_argument("--run-high", required=True, type=float)
ap.add_argument("--run-smooth", required=True, type=int)
ap.add_argument("--run-min-bp", required=True, type=int)
for o in ("masked-table", "masked-bed", "excluded-table", "excluded-bed", "pairs-table", "pieces-table",
          "duplicates-table", "runs-table", "windows", "summary"):
    ap.add_argument(f"--{o}", required=True)
a = ap.parse_args()

summary = []


def say(text=""):
    summary.append(text)


# --------------------------------------------------------------------------------- sequences
length = read_fai(a.fai)
order = {s: i for i, s in enumerate(length)}
chrom_re = re.compile(a.chromosome_pattern)


def hap(seq):
    return seq.split("_", 1)[0]


def is_chromosome(seq):
    return bool(chrom_re.search(seq.split("_", 1)[1]))


chroms = [s for s in length if is_chromosome(s)]
contigs = [s for s in length if not is_chromosome(s)]
gaps = read_bed(a.gaps)
gapset = IntervalSet()
for r in gaps.itertuples():
    gapset.add(r.seq, r.start, r.end)


def touches(seq, s, e):
    """gap, sequence end or no: what the stretch starts or ends at (within --gap-touch-bp)."""
    d = a.gap_touch_bp
    if gapset.covered(seq, max(0, s - d), s + d) or gapset.covered(seq, max(0, e - d), e + d):
        return "gap"
    if s < d or e > length[seq] - d:
        return "sequence end"
    return "no"


# ------------------------------------------------------------------------------------- depth
def share_inside(table, iset):
    """For every window of a table, the share of its bases that lie inside a set of intervals."""
    out = np.zeros(len(table))
    for seq, idx in table.groupby("seq", sort=False).indices.items():
        b, e = table.start.to_numpy()[idx], table.end.to_numpy()[idx]
        n = np.zeros(len(idx))
        for s0, e0 in iset.by.get(seq, []):
            n += np.clip(np.minimum(e, e0) - np.maximum(b, s0), 0, None)
        out[idx] = n / (e - b)
    return out


dep = read_depth(a.depth_q0, a.depth_q30)                    # the small windows of rule depth
dep = dep[dep.seq.isin(length)].reset_index(drop=True)
missing = [s for s in length if s not in set(dep.seq)]
if missing:
    raise SystemExit(f"the depth files have no windows for {len(missing)} sequences of --fai (first: {missing[0]}): "
                     "were the probe libraries mapped to this reference?")
small = int((dep.end - dep.start).max())
if a.window % small:
    raise SystemExit(f"--window {a.window} is not a multiple of the window of the depth files ({small})")
dep["acgt_share"] = 1 - share_inside(dep, gapset)
ok = dep.acgt_share >= 0.5
dep["depth"] = np.where(ok, dep.q0 / dep.acgt_share.where(ok, 1), np.nan)      # per base that is not N
dep["depth_q30"] = np.where(ok, dep.q30 / dep.acgt_share.where(ok, 1), np.nan)
depth = Depth(dep, small)


def to_windows(table, cols):
    """The small windows joined into windows of --window bases: the mean per base that is not N,
    over the small windows that have a value. A window that is N for more than half has none."""
    t = table.copy()
    t["w"] = t.start // a.window
    t["acgt"] = (t.end - t.start) * t.acgt_share
    agg = dict(start=("start", "min"), end=("end", "max"), acgt=("acgt", "sum"))
    for c in cols:
        t[c + "_n"] = np.where(t[c].notna(), t.acgt, 0.0)          # bases that carry a value
        t[c + "_x"] = t[c].fillna(0) * t[c + "_n"]
        agg[c + "_n"], agg[c + "_x"] = (c + "_n", "sum"), (c + "_x", "sum")
    g = t.groupby(["seq", "w"], sort=False).agg(**agg).reset_index()
    g["acgt_share"] = g.acgt / (g.end - g.start)
    for c in cols:
        has = (g.acgt_share >= 0.5) & (g[c + "_n"] > 0)
        g[c] = np.where(has, g[c + "_x"] / g[c + "_n"].where(has, 1), np.nan)
    return g[["seq", "start", "end", "acgt_share"] + cols]


win = to_windows(dep, ["depth", "depth_q30"])
full = win.seq.isin(chroms) & (win.end - win.start == a.window) & (win.acgt_share == 1)
H = float(win.loc[full, "depth"].median())
H30 = float(win.loc[full, "depth_q30"].median())


def rel(seq, s, e, col="depth"):
    return depth.mean(seq, int(s), int(e), col) / H


def copies_in_tree(stretches, col="depth"):
    return len(stretches) * depth.union_mean(stretches, col) / H


def verdict(c):
    return "one copy" if c < a.one_copy_below else "two copies" if c >= a.two_copies_from else "unclear"


# ------------------------------------------------------------------------- the decision rules
cand = pd.read_csv(a.pairs, sep="\t", dtype={"a_seq": str, "b_seq": str})
pieces = pd.read_csv(a.pieces, sep="\t", dtype={"piece_seq": str, "other_sequence": str}, keep_default_na=False, na_values=[""])
pieces["other_sequence"] = pieces.other_sequence.fillna("")
for c in ("other_start", "other_end", "differing_bases", "alignments"):
    pieces[c] = pieces[c].astype("Int64")                   # whole numbers, also where some pieces have no match


def same_pair(x, y):
    """Two candidates are one pair if both of their stretches overlap by half of the shorter one."""
    for u, v in ((x[0], y[0]), (x[1], y[1])):
        if u[0] != v[0] or min(u[2], v[2]) - max(u[1], v[1]) < 0.5 * min(u[2] - u[1], v[2] - v[1]):
            return False
    return True


def find_pairs(min_bp, max_div):
    """The pairs: the candidates within the thresholds, each pair once (found from both sides)."""
    c = cand[(cand.length_bp >= min_bp) & (cand.divergence_pct <= max_div)].sort_values("length_bp", ascending=False)
    out = []
    for r in c.itertuples():
        x = ((r.a_seq, r.a_start, r.a_end), (r.b_seq, r.b_start, r.b_end), r)
        if not any(same_pair(x, y) for y in out):
            out.append(x)
    return out


def decide(min_bp, max_div, one_copy_below):
    """Rules M1 and M2. Returns the masking decisions, the pairs with their decision, and the masked set."""
    masked, masks = IntervalSet(), []
    piece_rows = []
    for r in pieces.sort_values("length_bp").itertuples():
        row = dict(piece=(r.piece_seq, r.piece_start, r.piece_end), decision="")
        if r.duplicate == "yes":
            other = (r.other_sequence, int(r.other_start), int(r.other_end))
            c = copies_in_tree([row["piece"], other])
            share = masked.covered(*other) / (other[2] - other[1]) * 100
            if share > a.max_other_masked_pct:
                row["decision"] = f"not masked: {share:.0f}% of the stretch it repeats is already masked"
            else:
                masked.add(*row["piece"])
                masks.append(dict(stretch=row["piece"], rule="M1", other=other, divergence_pct=r.divergence_pct,
                                  differing_bases=int(r.differing_bases), copies=c, choice="",
                                  reason=(f"A piece of {r.length_bp:,} bp between {r.lies_between}. {r.matched_pct}% of it is matched by "
                                          f"{fmt(*other)} ({r.divergence_pct:.2f}% of positions differ, {int(r.differing_bases):,} differing bases). "
                                          f"It is tested like a contig outside the chromosomes: the reference already has this sequence, "
                                          f"so the piece is masked. Depth gives {c:.2f} copies in the tree for the two places together.")))
                row["decision"] = "masked (M1)"
        piece_rows.append(row)
    pair_rows = []
    found = find_pairs(min_bp, max_div)

    def other_places(i):
        """How many other pairs give a stretch of pair i a third place: one of their stretches
        covers half or more of it."""
        n = 0
        for j, q in enumerate(found):
            if j != i and any(u[0] == v[0] and min(u[2], v[2]) - max(u[1], v[1]) >= 0.5 * (u[2] - u[1])
                              for u in found[i][:2] for v in q[:2]):
                n += 1
        return n

    for i, (x, y, r) in enumerate(found):
        c = copies_in_tree([x, y])
        v = "one copy" if c < one_copy_below else "two copies" if c >= a.two_copies_from else "unclear"
        tx, ty = touches(*x), touches(*y)
        overlap = x[0] == y[0] and min(x[2], y[2]) > max(x[1], y[1])
        fx, fy = (masked.covered(*s) / (s[2] - s[1]) for s in (x, y))
        more = other_places(i)
        row = dict(a=x, b=y, r=r, copies=c, verdict=v, a_touches=tx, b_touches=ty, overlap=overlap, other_places=more,
                   masked_copy="", settled=False)
        if max(fx, fy) >= 0.9:
            row.update(decision=f"settled: stretch {'A' if fx >= fy else 'B'} is masked", settled=True)
        elif overlap:
            row["decision"] = "not masked: the two stretches overlap (an array of repeats)"
        elif v != "one copy":
            row["decision"] = f"not masked: depth gives {v}"
        elif more:
            row["decision"] = "not masked: the reference holds the sequence in more than two places"
        elif tx == "no" and ty == "no":
            row["decision"] = "not masked: neither stretch touches a gap or a sequence end"
        else:
            if (tx != "no") != (ty != "no"):
                m, why = ("A", f"it touches a {tx}") if tx != "no" else ("B", f"it touches a {ty}")
                why += " and the other copy does not"
            elif is_chromosome(x[0]) != is_chromosome(y[0]):
                m = "B" if is_chromosome(x[0]) else "A"
                why = f"both copies touch a gap or a sequence end, and this one is on an unplaced contig, the other on a chromosome"
            else:
                m, why = "B", "both copies touch a gap or a sequence end, and this one comes later in the reference"
            gone, stay = (x, y) if m == "A" else (y, x)
            if masked.covered(*stay) > 0:
                row["decision"] = "not masked: part of the copy that would stay is already masked"
            else:
                masked.add(*gone)
                masks.append(dict(stretch=gone, rule="M2", other=stay, divergence_pct=r.divergence_pct, differing_bases=int(r.differing_bases),
                                  copies=c, choice=why,
                                  reason=(f"Near-identical to {fmt(*stay)} over {gone[2] - gone[1]:,} bp ({r.divergence_pct:.2f}% of positions differ, "
                                          f"{int(r.differing_bases):,} differing bases). Depth gives {c:.2f} copies in the tree for the two places "
                                          f"together: the tree has this sequence once and the reference twice. Of the two, this copy is masked "
                                          f"because {why}.")))
                row.update(decision=f"stretch {m} masked (M2)", masked_copy=m, settled=True)
        pair_rows.append(row)
    return masks, pair_rows, piece_rows, masked


masks, pair_rows, piece_rows, masked = decide(a.pair_min_bp, a.pair_max_divergence, a.one_copy_below)

# -------------------------------------------------------------------------- tables: pairs, pieces
rows = []
for p in pair_rows:
    x, y, r = p["a"], p["b"], p["r"]
    if hap(x[0]) != hap(y[0]):
        kind = "between haplotypes"
        arr = "same chromosome" if x[0].split("_", 1)[1] == y[0].split("_", 1)[1] else "other sequence"
    else:
        kind = f"within {hap(x[0])}"
        arr = ("other sequence" if x[0] != y[0] else f"same sequence, overlapping, shifted by {abs(x[1] - y[1]):,} bp" if p["overlap"]
               else f"same sequence, {max(x[1], y[1]) - min(x[2], y[2]):,} bp between")
    rows.append(dict(kind=kind, arrangement=arr, a_seq=x[0], a_start=x[1], a_end=x[2], b_seq=y[0], b_start=y[1], b_end=y[2],
                     strand=r.strand, length_bp=x[2] - x[1], divergence_pct=r.divergence_pct, differing_bases=r.differing_bases,
                     a_touches=p["a_touches"], b_touches=p["b_touches"], other_places=p["other_places"], a_relative_depth=round(rel(*x), 2), b_relative_depth=round(rel(*y), 2),
                     copies_in_tree=round(p["copies"], 2), copies_in_tree_mapq30=round(copies_in_tree([x, y], "depth_q30"), 2),
                     verdict=p["verdict"], decision=p["decision"], _key=(order[x[0]], x[1], order[y[0]], y[1])))
near = pd.DataFrame(rows, columns=["kind", "arrangement", "a_seq", "a_start", "a_end", "b_seq", "b_start", "b_end", "strand", "length_bp",
                                   "divergence_pct", "differing_bases", "a_touches", "b_touches", "other_places", "a_relative_depth", "b_relative_depth",
                                   "copies_in_tree", "copies_in_tree_mapq30", "verdict", "decision", "_key"])
near = near.sort_values("_key").reset_index(drop=True)
near.insert(0, "pair", [f"P{i + 1:02d}" for i in range(len(near))])
pair_id = {k: p for k, p in zip(near._key, near.pair)}
near.drop(columns="_key").to_csv(a.pairs_table, sep="\t", index=False)

piece_decision = {p["piece"]: p["decision"] for p in piece_rows}
pt = pieces.copy()
pt["relative_depth"] = [round(rel(r.piece_seq, r.piece_start, r.piece_end), 2) for r in pt.itertuples()]
pt["copies_in_tree"] = [round(copies_in_tree([(r.piece_seq, r.piece_start, r.piece_end), (r.other_sequence, int(r.other_start), int(r.other_end))]), 2)
                        if r.duplicate == "yes" else np.nan for r in pt.itertuples()]
pt["verdict"] = [verdict(c) if not np.isnan(c) else "" for c in pt.copies_in_tree]
pt["decision"] = [piece_decision[(r.piece_seq, r.piece_start, r.piece_end)] for r in pt.itertuples()]
pt.to_csv(a.pieces_table, sep="\t", index=False)

# ----------------------------------------------------------------------------- tables: masks
masks.sort(key=lambda m: (order[m["stretch"][0]], m["stretch"][1]))
mt = pd.DataFrame([dict(mask=f"M{i + 1:02d}", seq=m["stretch"][0], start=m["stretch"][1], end=m["stretch"][2],
                        length_bp=m["stretch"][2] - m["stretch"][1], rule=m["rule"], other_copy=f"{m['other'][0]}:{m['other'][1]}-{m['other'][2]}",
                        divergence_pct=m["divergence_pct"], differing_bases=m["differing_bases"], copies_in_tree=round(m["copies"], 2),
                        choice=m["choice"], reason=m["reason"]) for i, m in enumerate(masks)],
                  columns=["mask", "seq", "start", "end", "length_bp", "rule", "other_copy", "divergence_pct", "differing_bases",
                           "copies_in_tree", "choice", "reason"])
mt.to_csv(a.masked_table, sep="\t", index=False)
mask_id = {m["stretch"]: f"M{i + 1:02d}" for i, m in enumerate(masks)}
with open(a.masked_bed, "w") as fh:
    for seq in length:
        for s, e in masked.by.get(seq, []):
            ids = ",".join(i for st, i in mask_id.items() if st[0] == seq and st[1] < e and st[2] > s)
            fh.write(f"{seq}\t{s}\t{e}\t{ids}\n")

# ------------------------------------------------------------ depth expected after masking
dep["expected"] = dep.depth
index = {k: g.index for k, g in dep.groupby("seq", sort=False)}
for m in masks:
    gone, stay = m["stretch"], m["other"]
    per_base = depth.mean(*gone) * (gone[2] - gone[1]) / (stay[2] - stay[1])     # the reads of the masked stretch, spread over the one that stays
    if np.isnan(per_base):
        continue
    g = dep.loc[index[stay[0]]]
    hit = (g.end > stay[1]) & (g.start < stay[2])
    share = (np.minimum(g.end[hit], stay[2]) - np.maximum(g.start[hit], stay[1])) / (g.end[hit] - g.start[hit])
    dep.loc[g.index[hit], "expected"] += share * per_base
dep.loc[share_inside(dep, masked) > 0.5, "expected"] = np.nan            # a masked stretch gets no reads
win = to_windows(dep, ["depth", "depth_q30", "expected"])
win["masked_share"] = share_inside(win, masked)
win.loc[win.masked_share > 0.5, "expected"] = np.nan
win["relative_depth"] = win.depth / H
win["relative_depth_mapq30"] = win.depth_q30 / H
win["relative_depth_expected"] = win.expected / H
win[["seq", "start", "end", "acgt_share", "masked_share", "relative_depth", "relative_depth_mapq30", "relative_depth_expected"]].to_csv(
    a.windows, sep="\t", index=False, float_format="%.3f")
index = {k: g.index for k, g in win.groupby("seq", sort=False)}

# ------------------------------------------------------------------------------- exclusions
excl = []


def exclude(stretch, rule, value, reason):
    for s, e in masked.outside(*stretch):
        excl.append(dict(seq=stretch[0], start=int(s), end=int(e), length_bp=int(e - s), rule=rule, value=value, reason=reason))


# E1: pairs that masking did not settle
for p, pid in zip(sorted(pair_rows, key=lambda p: (order[p["a"][0]], p["a"][1], order[p["b"][0]], p["b"][1])), near.pair):
    if p["settled"]:
        continue
    for me, other in ((p["a"], p["b"]), (p["b"], p["a"])):
        exclude(me, "E1", round(p["copies"], 2),
                f"Near-identical to {fmt(*other)} (pair {pid}, {p['r'].divergence_pct:.2f}% of positions differ). Depth gives {p['copies']:.2f} copies "
                f"in the tree for the two together ({p['verdict']}). {p['decision'][0].upper() + p['decision'][1:]}. Reads cannot be told apart "
                f"between the two places.")

# E2: fewer copies in the reference than in the tree
dups = pd.read_csv(a.duplicate_contigs, sep="\t", dtype={"contig": str, "other_sequence": str})
rows = []
for r in dups[dups.duplicate == "yes"].itertuples():
    row = dict(contig=r.contig, set=r.set, length_bp=r.length_bp, other_sequence=r.other_sequence, start=int(r.start), end=int(r.end),
               identity_pct=r.identity_pct)
    st = (r.other_sequence, int(r.start), int(r.end))
    if r.other_sequence not in length:
        row.update(verdict="not tested", decision="the sequence it repeats is not a nuclear sequence of the reference")
    elif masked.covered(*st) >= 0.9 * (st[2] - st[1]):
        row.update(verdict="not tested", decision="the stretch it repeats is masked")
    else:
        c = rel(*st)
        row.update(relative_depth=round(c, 2), relative_depth_mapq30=round(rel(*st, "depth_q30"), 2), copies_in_tree=round(c, 2),
                   verdict=verdict(c), decision="")
        if c >= a.one_copy_below:
            row["decision"] = "stretch excluded (E2)"
            exclude(st, "E2", round(c, 2),
                    f"The contig {r.contig} ({r.length_bp:,} bp) repeats this stretch and was left out of the reference as a duplicate. Depth gives "
                    f"{c:.2f} copies in the tree ({verdict(c)}), so the reads of more than one place may map here.")
    rows.append(row)
dd = pd.DataFrame(rows, columns=["contig", "set", "length_bp", "other_sequence", "start", "end", "identity_pct", "relative_depth",
                                 "relative_depth_mapq30", "copies_in_tree", "verdict", "decision"])
dd = dd.sort_values(["copies_in_tree", "contig"], ascending=[False, True], na_position="last")
dd.to_csv(a.duplicates_table, sep="\t", index=False)
for m in masks:
    if m["rule"] == "M1" and m["copies"] >= a.one_copy_below:
        exclude(m["other"], "E2", round(m["copies"], 2),
                f"The piece {fmt(*m['stretch'])} repeats this stretch and is masked ({mask_id[m['stretch']]}). Depth gives {m['copies']:.2f} copies in the tree "
                f"for the two together ({verdict(m['copies'])}), so the reads of more than one place may map here.")

# E3: runs of windows with odd depth, on the depth expected after masking
in_e12 = IntervalSet()
for x in excl:
    in_e12.add(x["seq"], x["start"], x["end"])
rows = []
for seq in length:
    g = win.loc[index[seq]].reset_index(drop=True)
    sm = g.relative_depth_expected.rolling(a.run_smooth, center=True, min_periods=1).median().to_numpy()
    cls = np.where(g.relative_depth_expected.isna(), "n", np.where(sm < a.run_none, "none", np.where(sm < a.run_low, "low",
                   np.where(sm > a.run_high, "high", "ok"))))
    i = 0
    while i < len(g):
        j = i
        while j + 1 < len(g) and cls[j + 1] == cls[i]:
            j += 1
        s, e = int(g.start[i]), int(g.end[j])
        if cls[i] not in ("ok", "n") and e - s >= a.run_min_bp:
            r_exp = float(g.relative_depth_expected[i:j + 1].median())
            share = in_e12.covered(seq, s, e) / (e - s)
            rows.append(dict(seq=seq, start=s, end=e, length_bp=e - s, depth=cls[i], relative_depth=round(r_exp, 2),
                             relative_depth_mapq30=round(float(g.relative_depth_mapq30[i:j + 1].median()), 2),
                             also_in=f"E1 or E2 ({share * 100:.0f}%)" if share >= 0.2 else ""))
            exclude((seq, s, e), "E3", round(r_exp, 2),
                    f"In a run of {e - s:,} bp ({fmt(seq, s, e)}) where the depth of the probe is {'absent' if cls[i] == 'none' else cls[i]}: "
                    f"a median of {r_exp:.2f} of single-copy depth" + (" (with the reads expected from masked copies added)." if masked.total() else "."))
        i = j + 1
runs = pd.DataFrame(rows, columns=["seq", "start", "end", "length_bp", "depth", "relative_depth", "relative_depth_mapq30", "also_in"])
runs.to_csv(a.runs_table, sep="\t", index=False)

et = pd.DataFrame(excl, columns=["seq", "start", "end", "length_bp", "rule", "value", "reason"])
et["_o"] = et.seq.map(order)
et = et.sort_values(["_o", "start", "rule"]).drop(columns="_o").rename(columns={"value": "copies_in_tree_or_relative_depth"})
et.to_csv(a.excluded_table, sep="\t", index=False)
excluded = IntervalSet()
for r in et.itertuples():
    excluded.add(r.seq, r.start, r.end)
with open(a.excluded_bed, "w") as fh:
    for seq in length:
        for s, e in excluded.by.get(seq, []):
            rules = sorted(set(et[(et.seq == seq) & (et.start < e) & (et.end > s)].rule))
            fh.write(f"{seq}\t{s}\t{e}\t{','.join(rules)}\n")

# ---------------------------------------------------------------------------------- summary
total = sum(length.values())
acgt = total - gapset.total()
div = pd.read_csv(a.divergence, sep="\t")
say("COPIES: WHERE THE REFERENCE AND THE TREE DISAGREE ON HOW OFTEN A STRETCH OCCURS")
say("Written by stage_01_genome/scripts/decide_masks.py. Coordinates: start counted from 0, end not included.")
say()
say("Settings (stage_01_genome/config.yaml, part `copies`; `depth_window` for the small windows):")
say(f"  window {a.window:,}; pair_min_bp {a.pair_min_bp:,}; pair_max_divergence_pct {a.pair_max_divergence}; gap_touch_bp {a.gap_touch_bp:,}; "
    f"max_other_masked_pct {a.max_other_masked_pct}; one_copy_below {a.one_copy_below}; two_copies_from {a.two_copies_from}")
say(f"  run_none {a.run_none}; run_low {a.run_low}; run_high {a.run_high}; run_smooth_windows {a.run_smooth}; run_min_bp {a.run_min_bp:,}; depth_window {small:,}")
say("  (The settings of the pieces and of the pair candidates are applied by scripts/copies_candidates.py.)")
say()
say("1. Sequences and depth")
say(f"  Nuclear sequences of the unmasked reference: {len(length)}, {total:,} bp ({len(chroms)} chromosomes, {sum(length[s] for s in chroms):,} bp; "
    f"{len(contigs)} unplaced contigs, {sum(length[s] for s in contigs):,} bp)")
for h in sorted(set(hap(s) for s in length), key=lambda h: min(order[s] for s in length if hap(s) == h)):
    c = [s for s in chroms if hap(s) == h]
    u = [s for s in contigs if hap(s) == h]
    say(f"    {h}: {len(c)} chromosomes, {sum(length[s] for s in c):,} bp; {len(u)} unplaced contigs, {sum(length[s] for s in u):,} bp"
        + (f" ({', '.join(u)})" if u else ""))
say(f"  Gaps (runs of N): {len(gaps)}, {gapset.total():,} bp; bases that are not N: {acgt:,}")
say(f"  Probe libraries: {', '.join(a.probe)}; depth measured in windows of {small:,} bp, joined into windows of {a.window:,} bp for single-copy depth and the runs")
for lib, path in zip(a.probe, a.flagstat):
    n = {}
    for line in open(path):
        m = re.match(r"(\d+) \+ \d+ (in total|primary$|primary mapped|properly paired|paired in sequencing)", line.rstrip())
        if m:
            n[m.group(2).rstrip("$")] = int(m.group(1))
    say(f"    {lib}: {n['primary']:,} reads, {n['primary mapped']:,} mapped ({n['primary mapped'] / n['primary'] * 100:.2f}%), "
        f"{n['properly paired']:,} in a proper pair ({n['properly paired'] / n['paired in sequencing'] * 100:.2f}%)")
say(f"  Single-copy depth (median window of the chromosomes, all reads): {H:.2f}x; at mapping quality 30 or more: {H30:.2f}x")
w = win[full]
say(f"  Full windows of the chromosomes: {len(w):,}")
for lab, lo, hi in ((f"below {a.run_none}", -1, a.run_none), (f"{a.run_none}-{a.run_low}", a.run_none, a.run_low), (f"{a.run_low}-{a.run_high}", a.run_low, a.run_high),
                    (f"above {a.run_high}", a.run_high, 1e9)):
    n = int(((w.relative_depth >= lo) & (w.relative_depth < hi)).sum()) if hi < 1e9 else int((w.relative_depth > a.run_high).sum())
    say(f"    relative depth {lab:10s}: {n:>7,} ({n / len(w) * 100:.2f}%)")
say()
say("2. Divergence between the haplotypes (primary alignments of one haplotype's sequences to the other's)")
for r in div[div.divergence_pct == "all"].itertuples():
    say(f"  {r.comparison}: {r.alignments:,} alignments, {r.aligned_bp:,} bp; divergence weighted by aligned length: "
        f"mean {r.mean_divergence_pct}%, median {r.median_divergence_pct}%")
first = div.comparison.iloc[0] if len(div) else ""
for r in div[(div.comparison == first) & (div.divergence_pct != "all")].itertuples():
    say(f"    {first}, divergence {r.divergence_pct:>7}%: {r.alignments:>6,} alignments, {r.aligned_bp:>12,} bp ({r.pct_of_aligned}%)")
say()
say("3. Pieces between gaps (rule M1)")
dp = pt[pt.duplicate == "yes"]
say(f"  Pieces: {len(pt)}, {pt.length_bp.sum():,} bp. Duplicates by alignment: {len(dp)}, {dp.length_bp.sum():,} bp. "
    f"Masked: {(pt.decision == 'masked (M1)').sum()}, {pt[pt.decision == 'masked (M1)'].length_bp.sum():,} bp")
for r in pt.itertuples():
    if r.other_sequence:
        say(f"    {fmt(r.piece_seq, r.piece_start, r.piece_end)} ({r.length_bp:,} bp, between {r.lies_between}) = "
            f"{fmt(r.other_sequence, r.other_start, r.other_end)} ({r.strand}): matched {r.matched_pct}%, divergence {r.divergence_pct:.2f}%, "
            f"{int(r.differing_bases):,} differing bases; duplicate {r.duplicate}"
            + (f"; copies in the tree {r.copies_in_tree} ({r.verdict}); {r.decision}" if r.duplicate == "yes" else f"; relative depth {r.relative_depth}"))
    else:
        say(f"    {fmt(r.piece_seq, r.piece_start, r.piece_end)} ({r.length_bp:,} bp, between {r.lies_between}): no other sequence matches it; "
            f"relative depth {r.relative_depth}")
say()
say(f"4. Near-identical pairs ({a.pair_min_bp:,} bp or more, differing at {a.pair_max_divergence}% of positions at most; rules M2 and E1)")
say(f"  Copies in the tree = 2 x mean depth over both stretches / single-copy depth. Below {a.one_copy_below}: one copy. "
    f"{a.two_copies_from} or more: two copies.")
say(f"  Pairs: {len(near)}, {near.length_bp.sum():,} bp")
for (k, v), g in near.groupby(["kind", "verdict"]):
    say(f"    {k:22s} {v:10s} {len(g):3d} pairs, {g.length_bp.sum():>10,} bp")
for d, g in near.groupby(near.decision.str.replace(r"stretch [AB]", "one stretch", regex=True)):
    say(f"    decision `{d}`: {len(g)} pairs, {g.length_bp.sum():,} bp")
for r in near.itertuples():
    say(f"    {r.pair} {fmt(r.a_seq, r.a_start, r.a_end)} = {fmt(r.b_seq, r.b_start, r.b_end)} ({r.strand}) {r.length_bp:,} bp, {r.divergence_pct:.2f}%, "
        f"{r.differing_bases:,} differing bases; A touches {r.a_touches}, B touches {r.b_touches}; other places {r.other_places}; relative depth {r.a_relative_depth} + {r.b_relative_depth}; "
        f"copies in the tree {r.copies_in_tree} (mapq30 {r.copies_in_tree_mapq30}), {r.verdict}; {r.decision}")
say()
say("5. Masked stretches (replaced by N in the mapping reference)")
say(f"  Decisions: {len(mt)} ({(mt.rule == 'M1').sum()} by M1, {(mt.rule == 'M2').sum()} by M2). Masked bases: {masked.total():,} "
    f"({masked.total() / acgt * 100:.2f}% of the nuclear bases that are not N), in {len(masked.rows())} stretches after merging")
for rule in ("M1", "M2"):
    say(f"    {rule}: {(mt.rule == rule).sum()} stretches, {mt[mt.rule == rule].length_bp.sum():,} bp")
for h in sorted(set(hap(s) for s in length), key=lambda h: min(order[s] for s in length if hap(s) == h)):
    n = sum(e - s for seq, s, e in masked.rows() if hap(seq) == h)
    c = sum(e - s for seq, s, e in masked.rows() if hap(seq) == h and is_chromosome(seq))
    say(f"    {h}: {n:,} bp ({c:,} bp in chromosomes, {n - c:,} bp in unplaced contigs)")
for seq in length:
    n = sum(e - s for s, e in masked.by.get(seq, []))
    if n:
        say(f"    {seq}: {n:,} bp of {length[seq]:,} bp")
stay = IntervalSet()
for m in masks:
    stay.add(*m["other"])
say(f"  The stretches that stay and get their reads: {stay.total():,} bp")
for r in mt.itertuples():
    say(f"    {r.mask} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp) {r.rule}; the copy that stays: {r.other_copy}; "
        f"copies in the tree {r.copies_in_tree}" + (f"; masked because {r.choice}" if r.choice else ""))
say()
say("6. Depth test of the duplicate contigs that stage 1 left out (rule E2)")
say("  Copies in the tree = depth of the stretch that the contig repeats / single-copy depth (the contig is not in the reference, so its reads map there).")
for v in ("one copy", "unclear", "two copies", "not tested"):
    g = dd[dd.verdict == v]
    say(f"    {v:10s} {len(g):3d} contigs, {g.length_bp.sum():>10,} bp")
t = dd[dd.copies_in_tree.notna()]
if len(t):
    say(f"  Median copies in the tree: {t.copies_in_tree.median():.2f}; range {t.copies_in_tree.min():.2f}-{t.copies_in_tree.max():.2f}")
for r in dd[dd.verdict.isin(["unclear", "two copies"])].itertuples():
    say(f"    {r.contig} ({r.length_bp:,} bp) = {fmt(r.other_sequence, r.start, r.end)}, identity {r.identity_pct}%: copies {r.copies_in_tree}; {r.verdict}")
for d, g in dd[dd.verdict == "not tested"].groupby("decision"):
    say(f"    not tested, {d}: {len(g)} contigs, {g.length_bp.sum():,} bp")
say()
say(f"7. Runs of {a.run_min_bp:,} bp or more with odd depth (rule E3; running median of {a.run_smooth} windows; depth expected after masking)")
for c in ("none", "low", "high"):
    g = runs[runs.depth == c]
    say(f"    {c:5s} {len(g):3d} runs, {g.length_bp.sum():>10,} bp; not in a stretch of E1 or E2: {(g.also_in == '').sum()} runs, {g[g.also_in == ''].length_bp.sum():,} bp")
near_end = runs[[is_chromosome(r.seq) and (r.start < 100_000 or r.end > length[r.seq] - 100_000) for r in runs.itertuples()]]
say(f"  Runs that reach to within 100,000 bp of an end of a chromosome: {len(near_end)}, {near_end.length_bp.sum():,} bp")
say("  The class (none, low, high) is that of the running median. The depth given for a run is the median of its windows.")
for r in runs.itertuples():
    say(f"    {r.depth:5s} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp) median relative depth {r.relative_depth} (mapq30 {r.relative_depth_mapq30})"
        + (f"; also in {r.also_in}" if r.also_in else ""))
say()
say("8. Excluded stretches (kept in the reference, not to be used for calling)")
say(f"  Excluded bases: {excluded.total():,} ({excluded.total() / acgt * 100:.2f}% of the nuclear bases that are not N), in {len(excluded.rows())} stretches after merging")
for rule in ("E1", "E2", "E3"):
    s = IntervalSet()
    for r in et[et.rule == rule].itertuples():
        s.add(r.seq, r.start, r.end)
    say(f"    {rule}: {len(et[et.rule == rule])} rows, {s.total():,} bp")
only3 = IntervalSet()
for r in et[et.rule != "E3"].itertuples():
    only3.add(r.seq, r.start, r.end)
say(f"    E3 alone (not in E1 or E2): {excluded.total() - only3.total():,} bp")
for h in sorted(set(hap(s) for s in length), key=lambda h: min(order[s] for s in length if hap(s) == h)):
    n = sum(e - s for seq, s, e in excluded.rows() if hap(seq) == h)
    say(f"    {h}: {n:,} bp")
for seq in length:
    n = sum(e - s for s, e in excluded.by.get(seq, []))
    if n:
        say(f"    {seq}: {n:,} bp of {length[seq]:,} bp ({n / length[seq] * 100:.2f}%)")
merged = []
for seq, s, e in excluded.rows():
    rules = sorted(set(et[(et.seq == seq) & (et.start < e) & (et.end > s)].rule))
    merged.append((e - s, seq, s, e, ", ".join(rules)))
big = [m for m in merged if m[0] >= 100_000]
say(f"  Stretches of 100,000 bp or more after merging: {len(big)}, {sum(m[0] for m in big):,} bp. The 20 longest:")
for n, seq, s, e, rules in sorted(merged, reverse=True)[:20]:
    say(f"    {fmt(seq, s, e)} ({n:,} bp) {rules}")
say(f"  Masked or excluded: {masked.total() + excluded.total():,} bp ({(masked.total() + excluded.total()) / acgt * 100:.2f}% of the nuclear bases that are not N)")
say()
say("9. What other thresholds would give (rules M1 and M2 only; all else as configured)")
say(f"  As configured: pairs of {a.pair_min_bp:,} bp or more within {a.pair_max_divergence}%; one copy below {a.one_copy_below}: "
    f"{len(mt)} decisions, {masked.total():,} bp masked")
for label, values, kw in (("pairs of at least (bp)", sorted(set([10_000, 20_000, 30_000, 40_000, 50_000, a.pair_min_bp])), "min_bp"),
                          ("pair divergence at most (%)", sorted(set([0.25, 0.5, 1.0, a.pair_max_divergence])), "max_div"),
                          ("one copy below", sorted(set([1.2, 1.3, 1.4, 1.5, a.one_copy_below])), "one_copy_below")):
    for v in values:
        args = dict(min_bp=a.pair_min_bp, max_div=a.pair_max_divergence, one_copy_below=a.one_copy_below)
        args[kw] = v
        m2, p2, _, s2 = decide(**args)
        say(f"    {label} {v:>8,}: {len(p2):3d} pairs; {sum(x['rule'] == 'M2' for x in m2):2d} masked by M2; {len(m2):2d} decisions, {s2.total():>10,} bp masked")
say(f"  (The candidates hold alignments of {cand.length_bp.min() if len(cand) else 0:,} bp or more within "
    f"{cand.divergence_pct.max() if len(cand) else 0:.2f}%, so looser thresholds than those cannot be shown.)")
open(a.summary, "w").write("\n".join(summary) + "\n")
print("\n".join(summary[:12]))
print(f"masked {masked.total():,} bp in {len(mt)} decisions; excluded {excluded.total():,} bp")
