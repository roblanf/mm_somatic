#!/usr/bin/env python
"""What the mapping with decoys adds to the list of stretches that are not used.

The list of before (--before, rules E1 to E6: scripts/decide_masks.py and
scripts/mapping_exclusions.py) was made from the first mapping. When the decoys were added to the
reference, all libraries were mapped again, and scripts/round_compare.py found the stretches
whose depth fell. One rule adds them. Nothing is taken off the list, and the reference does not
change: an excluded stretch stays in the reference, reads still map to it, and it is not used
for calling.

RULE (applied if named in --rules)
  E7  Every stretch on a haplotype that lost --threshold of single-copy depth or more when the
      decoys were added (--stretches: pooled depth of the libraries in use, in all reads or in
      reads at mapping quality 30 or more, neighbouring windows joined). Reads that were placed
      there in the first mapping are on a decoy in the second, or at another place: they were
      not placed there with confidence, and the reads that remain may be no better.
      A stretch on a sequence that is not a haplotype is left out: nothing is called there.

OUTPUT
  --added        one row per added stretch: the columns of the list of before, and `new_bp`,
                 the bases of the stretch that the list did not hold before
  --final-table  the list of before and the added stretches, one row per stretch and rule
  --final-bed    the same, merged: seq, start, end, rules. This is the list for the later stages.
  --summary      every number
"""
import argparse

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--before", required=True, help="the list after the first mapping, one row per stretch and rule (rules E1 to E6)")
ap.add_argument("--stretches", required=True, help="the stretches that lost depth (round_compare.py)")
ap.add_argument("--threshold", type=float, required=True, help="the loss that made a stretch (round_compare.py --stretch-threshold)")
ap.add_argument("--fai", required=True, help="index of the mapping reference")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--rules", nargs="*", default=[], choices=["E7"])
for o in ("added", "final-table", "final-bed", "summary"):
    ap.add_argument(f"--{o}", required=True)
a = ap.parse_args()

fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
order = {s: i for i, s in enumerate(fai.seq)}
total = int(fai.length.sum())
is_hap = lambda seq: seq.split("_", 1)[0] in a.haplotypes
nuclear = int(fai.length[fai.seq.map(is_hap)].sum())
before = pd.read_csv(a.before, sep="\t", keep_default_na=False, dtype={"seq": str})
cols = list(before.columns)                            # seq, start, end, length_bp, rule, copies_in_tree_or_relative_depth, reason


def fmt(seq, s, e):
    return f"{seq}:{int(s):,}-{int(e):,}"


def merge(t):
    """Merged intervals: rows (seq, start, end, rules), in the order of the reference."""
    out = []
    for r in t.assign(o=t.seq.map(order)).sort_values(["o", "start", "end"]).itertuples():
        if out and out[-1][0] == r.seq and r.start <= out[-1][2]:
            out[-1][2] = max(out[-1][2], int(r.end))
            out[-1][3].add(r.rule)
        else:
            out.append([r.seq, int(r.start), int(r.end), {r.rule}])
    return out


def bases(m):
    return sum(e - s for _, s, e, _ in m)


merged_before = merge(before)


def held(seq, s, e):
    """Bases of [s, e) that the list of before holds."""
    return sum(max(0, min(e, y) - max(s, x)) for q, x, y, _ in merged_before if q == seq)


S = pd.read_csv(a.stretches, sep="\t", keep_default_na=False, dtype={"seq": str})
unknown = set(S.seq) - set(order)
if unknown:
    raise SystemExit(f"a stretch is on a sequence that the mapping reference does not have: {sorted(unknown)[0]}")
on_hap = S[S.seq.map(is_hap)]
rows = []
if "E7" in a.rules:
    for r in on_hap.itertuples():
        rows.append([r.seq, r.start, r.end, r.end - r.start, "E7", r.change_all,
                     f"Depth changed by {r.change_all} of single-copy depth when the decoys were added to the reference "
                     f"({r.change_mapq30} at mapping quality 30 or more; the rule takes a loss of {a.threshold:g} or more in either). "
                     f"{r.reads_left_for_decoys:,} reads that were here are on a decoy in the second mapping."])
added = pd.DataFrame(rows, columns=cols)
added["new_bp"] = [r.length_bp - held(r.seq, r.start, r.end) for r in added.itertuples()]
added = added.assign(o=added.seq.map(order)).sort_values(["o", "start", "rule"]).drop(columns="o")
added.to_csv(a.added, sep="\t", index=False)

final = pd.concat([before, added[cols]], ignore_index=True)
final = final.assign(o=final.seq.map(order)).sort_values(["o", "start", "end", "rule"]).drop(columns="o")
final.to_csv(a.final_table, sep="\t", index=False)
merged_final = merge(final)
with open(a.final_bed, "w") as fh:
    for seq, s, e, rules in merged_final:
        fh.write(f"{seq}\t{s}\t{e}\t{','.join(sorted(rules))}\n")

out = []


def say(text=""):
    out.append(text)


b0, b1 = bases(merged_before), bases(merged_final)
say("Stretches that are not used: what the mapping with decoys adds")
say(f"  Before (rules E1 to E6, {a.before}): {len(before)} rows, {len(merged_before)} stretches when merged, {b0:,} bp "
    f"({100 * b0 / total:.2f}% of the mapping reference).")
say(f"  Rules applied here: {' '.join(a.rules) if a.rules else 'none'}. A stretch lost {a.threshold:g} of single-copy depth or more, "
    f"in all reads or in reads at mapping quality 30 or more.")
say(f"  Stretches that lost depth ({a.stretches}): {len(S)}; on the haplotypes: {len(on_hap)} ({int((on_hap.end - on_hap.start).sum()):,} bp); "
    f"on other sequences, left out: {len(S) - len(on_hap)}.")
if "E7" in a.rules:
    say(f"  E7 (stretches on a haplotype that lost depth to the decoys): {len(added)} stretches, {int(added.length_bp.sum()):,} bp; "
        f"not on the list before: {int(added.new_bp.sum()):,} bp in {int((added.new_bp > 0).sum())} stretches.")
say(f"  After (rules E1 to E7, {a.final_bed}): {len(final)} rows, {len(merged_final)} stretches when merged, {b1:,} bp "
    f"({100 * b1 / total:.2f}% of the mapping reference; {100 * b1 / nuclear:.2f}% of the haplotypes' sequences). Added: {b1 - b0:,} bp.")
say()
say("Added stretches")
for r in added.itertuples():
    say(f"  {r.rule} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp, {r.new_bp:,} new): {r.reason}")
with open(a.summary, "w") as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
