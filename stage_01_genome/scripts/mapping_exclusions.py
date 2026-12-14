#!/usr/bin/env python
"""What the mapping of all libraries adds to the list of stretches that are not used.

The list that rule copies_decide wrote (report_files/excluded_regions.tsv, rules E1 to E3) was
decided before the mapping, from the genome's alignment to itself and from the read depth of the
probe libraries of one branch. The mapping of all libraries is the first measurement of every
branch. Three rules add what it shows. Nothing is taken off the list, and the mapping reference
does not change: an excluded stretch stays in the reference, reads still map to it, and it is
not used for calling.

RULES (those named in --rules are applied)
  E4  Every run of odd depth measured on the pool of the libraries in use (--measured-runs:
      check 2 of mapping_depth_checks.py, which uses the thresholds of rule E3).
  E5  The copy that stays of a masked stretch, if its pooled depth at mapping quality 30 or
      more is below --stays-min-mapq30 of single-copy depth (--stays: check 1). Masking was to
      leave one copy that reads map to with confidence; here they still do not, so another
      near-identical place is left.
  E6  Every stretch where a branch differs from the others in read depth (--branch-stretches:
      checks 4 and 5). The branches have different numbers of copies there, so a difference
      between branches in the reads is no evidence of a point mutation.

OUTPUT
  --added        one row per added stretch: the columns of excluded_regions.tsv, and `new_bp`,
                 the bases of the stretch that the list did not hold before
  --final-table  the list of before and the added stretches, one row per stretch and rule
  --final-bed    the same, merged: seq, start, end, rules. scripts/decoy_exclusions.py adds rule
                 E7 to this list after the mapping with decoys, and writes the list for the
                 later stages.
  --summary      every number
"""
import argparse

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--before", required=True, help="report_files/excluded_regions.tsv (rules E1 to E3)")
ap.add_argument("--measured-runs", required=True, help="report_files/mapping_depth_runs.tsv")
ap.add_argument("--stays", required=True, help="report_files/mapping_stays.tsv")
ap.add_argument("--branch-stretches", required=True, help="report_files/mapping_leaves_at_branch_runs.tsv")
ap.add_argument("--fai", required=True, help="index of the mapping reference")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--rules", nargs="*", default=[], choices=["E4", "E5", "E6"])
ap.add_argument("--stays-min-mapq30", required=True, type=float)
for o in ("added", "final-table", "final-bed", "summary"):
    ap.add_argument(f"--{o}", required=True)
a = ap.parse_args()

fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["seq", "length"], dtype={"seq": str})
order = {s: i for i, s in enumerate(fai.seq)}
total = int(fai.length.sum())
nuclear = int(fai.length[fai.seq.str.split("_", n=1).str[0].isin(a.haplotypes)].sum())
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


rows = []
if "E4" in a.rules:
    words = {"none": "almost no reads map", "low": "the depth of all libraries is low", "high": "the depth of all libraries is high"}
    for r in pd.read_csv(a.measured_runs, sep="\t", keep_default_na=False, dtype={"seq": str}).itertuples():
        rows.append([r.seq, r.start, r.end, r.end - r.start, "E4", r.relative_depth,
                     f"In a run of {r.end - r.start:,} bp ({fmt(r.seq, r.start, r.end)}) where {words[r.depth]}: a median of {r.relative_depth} of "
                     f"single-copy depth, measured on all libraries in use."])
if "E5" in a.rules:
    for r in pd.read_csv(a.stays, sep="\t", keep_default_na=False).itertuples():
        if float(r.relative_depth_mapq30) < a.stays_min_mapq30:
            seq, span = r.stays.rsplit(":", 1)
            s, e = (int(x) for x in span.split("-"))
            rows.append([seq, s, e, e - s, "E5", r.relative_depth_mapq30,
                         f"The copy that stays for the masked stretch {r.mask} ({r.masked_stretch}). Its depth is {r.relative_depth} of single-copy depth, "
                         f"but {r.relative_depth_mapq30} at mapping quality 30 or more (below {a.stays_min_mapq30}): reads still cannot be placed here with confidence."])
if "E6" in a.rules:
    for r in pd.read_csv(a.branch_stretches, sep="\t", keep_default_na=False, dtype={"seq": str}).itertuples():
        rows.append([r.seq, r.start, r.end, r.end - r.start, "E6", r.median_relative_depth,
                     f"Branches differ in read depth here, so in the number of copies (branches with a run: {r.branches_with_a_run}). "
                     f"The median relative depth of the branches is {r.median_relative_depth}."])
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
say("Stretches that are not used: what the mapping of all libraries adds")
say(f"  Before the mapping (rules E1 to E3, {a.before}): {len(before)} rows, {len(merged_before)} stretches when merged, {b0:,} bp "
    f"({100 * b0 / total:.2f}% of the mapping reference).")
say(f"  Rules applied here: {' '.join(a.rules) if a.rules else 'none'}. E5 threshold: depth at mapping quality 30 or more below {a.stays_min_mapq30} of single-copy depth.")
for rule, what in (("E4", "runs of odd depth, measured on all libraries in use"), ("E5", "copies that stay of masked stretches, still without confident mapping"),
                   ("E6", "stretches where a branch differs from the others")):
    x = added[added.rule == rule]
    if rule in a.rules:
        say(f"  {rule} ({what}): {len(x)} stretches, {int(x.length_bp.sum()):,} bp; not on the list before: {int(x.new_bp.sum()):,} bp in {int((x.new_bp > 0).sum())} stretches.")
say(f"  After (rules E1 to E6, {a.final_bed}): {len(final)} rows, {len(merged_final)} stretches when merged, {b1:,} bp "
    f"({100 * b1 / total:.2f}% of the mapping reference; {100 * b1 / nuclear:.2f}% of the haplotypes' sequences). Added: {b1 - b0:,} bp.")
say()
say("Added stretches with bases that the list did not hold before")
for r in added[added.new_bp > 0].itertuples():
    say(f"  {r.rule} {fmt(r.seq, r.start, r.end)} ({r.length_bp:,} bp, {r.new_bp:,} new; value {r.copies_in_tree_or_relative_depth}): {r.reason}")
with open(a.summary, "w") as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
