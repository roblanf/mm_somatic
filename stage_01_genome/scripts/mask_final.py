#!/usr/bin/env python
"""The mask that the later stages start from: the masked and the excluded stretches in positions
of the corrected reference, with what the mapping to the corrected reference adds.

Run by stage_01_genome/Snakefile (rule mask_final). Nothing here names a sequence or a position.

The two lists were decided on the mappings before the correction (rules M1 and M2, and E1 to E7)
and then moved to the positions of the corrected reference (scripts/lift_lists.py). The mapping
to the corrected reference is the one that the later stages use. So the three rules that read a
mapping are applied to it once more, on the tables that the same checks
(scripts/mapping_depth_checks.py) made from it. The rules are those of
scripts/mapping_exclusions.py, word for word:

RULES (those named in --rules are applied again)
  E4  Every run of odd depth measured on the pool of the libraries in use (--measured-runs).
  E5  The copy that stays of a masked stretch, if its pooled depth at mapping quality 30 or
      more is below --stays-min-mapq30 of single-copy depth (--stays).
  E6  Every stretch where a branch differs from the others in read depth (--branch-stretches).

Nothing is taken off a list. A stretch that an earlier mapping put on the list stays on it,
whatever the new mapping shows there. The windows of the two references do not start at the
same bases, so most of what the rules add is the edge of a stretch that was already listed.

OUTPUT
  --added    one row per stretch that the rules give on the new mapping: the columns of the
             excluded list, and `new_bp`, the bases that neither list held before
  --table    the mask, one row per stretch and rule:
               list        masked (N in the reference) or excluded (in the reference, not used)
               seq, start, end, length_bp     as in a BED file: start from 0, end not included
               rule        M1, M2, or E1 to E7
               name        the name of a masked stretch (M01, ...); empty for an excluded one
               value       copies in the tree, or relative depth, as the rule measured it
               reason      in words
               decided_on  the mapping that the row was decided on: --label-moved for a row
                           that was moved, --label-new for a row added here
               the columns with the positions before the move, as scripts/lift_lists.py named
               them; empty for a row added here
  --bed      the same bases, merged: seq, start, end, lists (masked, excluded or both), rules.
             No two rows overlap or touch. This is the file that the later stages read.
  --summary  every number
"""
import argparse
import csv
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--masked", required=True, help="the masked stretches, moved (table)")
ap.add_argument("--excluded", required=True, help="the excluded stretches, moved (table, one row per stretch and rule)")
ap.add_argument("--measured-runs", required=True)
ap.add_argument("--stays", required=True)
ap.add_argument("--branch-stretches", required=True)
ap.add_argument("--fai", required=True, help="index of the corrected reference")
ap.add_argument("--haplotypes", required=True, nargs="+")
ap.add_argument("--rules", nargs="*", default=[], choices=["E4", "E5", "E6"])
ap.add_argument("--stays-min-mapq30", required=True, type=float)
ap.add_argument("--label-moved", required=True)
ap.add_argument("--label-new", required=True)
for o in ("added", "table", "bed", "summary"):
    ap.add_argument(f"--{o}", required=True)
a = ap.parse_args()


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


length = {}
with open(a.fai) as f:
    for line in f:
        c = line.split("\t")
        length[c[0]] = int(c[1])
order = {s: i for i, s in enumerate(length)}
nuclear = sum(n for s, n in length.items() if s.split("_", 1)[0] in a.haplotypes)


def fmt(seq, s, e):
    return f"{seq}:{int(s):,}-{int(e):,}"


def merge(rows):
    """Merged intervals of rows (seq, start, end, list, rule): [seq, start, end, lists, rules]. Rows that touch are joined."""
    out = []
    for seq, s, e, lst, rule in sorted(rows, key=lambda r: (order[r[0]], r[1], r[2])):
        if out and out[-1][0] == seq and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
            out[-1][3].add(lst)
            out[-1][4].add(rule)
        else:
            out.append([seq, s, e, {lst}, {rule}])
    return out


def bases(m):
    return sum(r[2] - r[1] for r in m)


masked = read(a.masked)
excluded = read(a.excluded)
old_cols = [c for c in excluded[0] if c.startswith(("start_", "end_"))]           # the positions before the move
ex_cols = [c for c in excluded[0] if c not in old_cols]                           # seq, start, end, length_bp, rule, value, reason
value_col = ex_cols[5]

rows = []            # the mask: list, seq, start, end, rule, name, value, reason, decided_on, old positions
for r in masked:
    rows.append(["masked", r["seq"], int(r["start"]), int(r["end"]), r["rule"], r["mask"], r["copies_in_tree"], r["reason"], a.label_moved] + [r.get(c, "") for c in old_cols])
for r in excluded:
    rows.append(["excluded", r["seq"], int(r["start"]), int(r["end"]), r["rule"], "", r[value_col], r["reason"], a.label_moved] + [r[c] for c in old_cols])
merged_before = merge([(r[1], r[2], r[3], r[0], r[4]) for r in rows])
merged_excluded_before = merge([(r[1], r[2], r[3], r[0], r[4]) for r in rows if r[0] == "excluded"])


def held(seq, s, e):
    """Bases of [s, e) that the two lists held before."""
    return sum(max(0, min(e, y) - max(s, x)) for q, x, y, _, _ in merged_before if q == seq)


added = []           # seq, start, end, rule, value, reason
if "E4" in a.rules:
    words = {"none": "almost no reads map", "low": "the depth of all libraries is low", "high": "the depth of all libraries is high"}
    for r in read(a.measured_runs):
        s, e = int(r["start"]), int(r["end"])
        added.append([r["seq"], s, e, "E4", r["relative_depth"],
                      f"In a run of {e - s:,} bp ({fmt(r['seq'], s, e)}) where {words[r['depth']]}: a median of {r['relative_depth']} of "
                      f"single-copy depth, measured on all libraries in use, mapped to the corrected reference."])
if "E5" in a.rules:
    for r in read(a.stays):
        if float(r["relative_depth_mapq30"]) < a.stays_min_mapq30:
            seq, span = r["stays"].rsplit(":", 1)
            s, e = (int(x) for x in span.split("-"))
            added.append([seq, s, e, "E5", r["relative_depth_mapq30"],
                          f"The copy that stays for the masked stretch {r['mask']} ({r['masked_stretch']}). Its depth is {r['relative_depth']} of single-copy depth, "
                          f"but {r['relative_depth_mapq30']} at mapping quality 30 or more (below {a.stays_min_mapq30}), in the mapping to the corrected reference: "
                          f"reads still cannot be placed here with confidence."])
if "E6" in a.rules:
    for r in read(a.branch_stretches):
        s, e = int(r["start"]), int(r["end"])
        added.append([r["seq"], s, e, "E6", r["median_relative_depth"],
                      f"Branches differ in read depth here, so in the number of copies (branches with a run: {r['branches_with_a_run']}), in the mapping to the "
                      f"corrected reference. The median relative depth of the branches is {r['median_relative_depth']}."])
added.sort(key=lambda r: (order[r[0]], r[1], r[3]))
for r in added:
    if r[0] not in length or not 0 <= r[1] < r[2] <= length[r[0]]:
        sys.exit(f"a stretch does not lie in its sequence: {r[:4]}")
    r.append(r[2] - r[1] - held(r[0], r[1], r[2]))

with open(a.added, "w") as out:
    out.write("\t".join(ex_cols + ["new_bp"]) + "\n")
    for seq, s, e, rule, value, reason, new in added:
        out.write("\t".join(map(str, [seq, s, e, e - s, rule, value, reason, new])) + "\n")

for seq, s, e, rule, value, reason, new in added:
    rows.append(["excluded", seq, s, e, rule, "", value, reason, a.label_new] + ["" for _ in old_cols])
rows.sort(key=lambda r: (order[r[1]], r[2], r[3], r[0], r[4]))
with open(a.table, "w") as out:
    out.write("\t".join(["list", "seq", "start", "end", "length_bp", "rule", "name", "value", "reason", "decided_on"] + old_cols) + "\n")
    for r in rows:
        out.write("\t".join(map(str, r[:4] + [r[3] - r[2]] + r[4:])) + "\n")

merged = merge([(r[1], r[2], r[3], r[0], r[4]) for r in rows])
for i, (seq, s, e, _, _) in enumerate(merged):
    if not 0 <= s < e <= length[seq]:
        sys.exit(f"a stretch of the mask does not lie in its sequence: {seq} {s} {e}")
    if i and merged[i - 1][0] == seq and merged[i - 1][2] >= s:
        sys.exit(f"two rows of the mask overlap or touch: {seq} {s}")
with open(a.bed, "w") as out:
    for seq, s, e, lists, rules in merged:
        out.write(f"{seq}\t{s}\t{e}\t{','.join(sorted(lists, reverse=True))}\t{','.join(sorted(rules))}\n")

merged_masked = merge([(r[1], r[2], r[3], r[0], r[4]) for r in rows if r[0] == "masked"])
merged_excluded = merge([(r[1], r[2], r[3], r[0], r[4]) for r in rows if r[0] == "excluded"])
both = bases(merged_masked) + bases(merged_excluded) - bases(merged)
L = ["The mask in positions of the corrected reference", "=" * 49, "",
     f"The haplotypes' sequences have {nuclear:,} bp in the corrected reference. Shares below are of that.", "",
     f"Moved from the positions before the correction ({a.label_moved}):",
     f"   masked: {len(masked)} stretches, {bases(merged_masked):,} bp ({100 * bases(merged_masked) / nuclear:.2f}%)",
     f"   excluded: {len(excluded)} rows, {len(merged_excluded_before)} stretches when merged, {bases(merged_excluded_before):,} bp "
     f"({100 * bases(merged_excluded_before) / nuclear:.2f}%)",
     f"   both lists merged: {len(merged_before)} stretches, {bases(merged_before):,} bp ({100 * bases(merged_before) / nuclear:.2f}%)", "",
     f"Rules applied again on the mapping to the corrected reference ({a.label_new}): {' '.join(a.rules) if a.rules else 'none'}. "
     f"E5 threshold: depth at mapping quality 30 or more below {a.stays_min_mapq30} of single-copy depth."]
for rule, what in (("E4", "runs of odd depth, measured on all libraries in use"), ("E5", "copies that stay of masked stretches, still without confident mapping"),
                   ("E6", "stretches where a branch differs from the others")):
    if rule in a.rules:
        x = [r for r in added if r[3] == rule]
        L.append(f"   {rule} ({what}): {len(x)} stretches, {sum(r[2] - r[1] for r in x):,} bp; on neither list before: "
                 f"{sum(r[6] for r in x):,} bp in {sum(1 for r in x if r[6] > 0)} stretches.")
L += ["",
      f"The mask ({a.bed}): {len(merged)} stretches, {bases(merged):,} bp ({100 * bases(merged) / nuclear:.2f}%). Added here: {bases(merged) - bases(merged_before):,} bp.",
      f"   masked: {len(merged_masked)} stretches, {bases(merged_masked):,} bp ({100 * bases(merged_masked) / nuclear:.2f}%)",
      f"   excluded: {len(merged_excluded)} stretches when merged, {bases(merged_excluded):,} bp ({100 * bases(merged_excluded) / nuclear:.2f}%)",
      f"   on both lists: {both:,} bp",
      f"   the haplotypes' sequences outside the mask: {nuclear - bases(merged):,} bp ({100 * (nuclear - bases(merged)) / nuclear:.2f}%)", "",
      "Stretches of the rules applied again with bases that neither list held before"]
for seq, s, e, rule, value, reason, new in added:
    if new > 0:
        L.append(f"   {rule} {fmt(seq, s, e)} ({e - s:,} bp, {new:,} new; value {value}): {reason}")
open(a.summary, "w").write("\n".join(L) + "\n")
print("\n".join(L))
