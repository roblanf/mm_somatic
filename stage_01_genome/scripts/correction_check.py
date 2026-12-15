#!/usr/bin/env python3
"""Checks of the corrected reference and of its chain file. Run by stage_01_genome/Snakefile
(rules cor_check_positions and cor_check).

The corrected reference is written by bcftools consensus. Here the changes are made a second
time, by this script, from the same list of changes, and the two results are compared. The
chain file is tested with liftOver (UCSC), a tool that had no part in making it.

Words
  change     one record of the VCF file of changes, in its shortest form: a substitution of one
             base, or an insertion or deletion written with the base before it
  old, new   the reference before the correction, and after it

Two modes

  positions   writes the test positions as a BED file of single bases of the old reference:
              every --every-th base of each sequence that has a change, and every base from the
              one before a change to the one after it. The name of each row is its old
              position (0-based).

  check       1. every sequence with a change, made again here, is the sequence in the new
                 reference, base for base; its new length is the old length plus the bases
                 inserted minus the bases deleted
              2. every sequence without a change is the same in the old and the new reference
              3. the new reference has the same sequences in the same order, and its index
                 (.fai) has their lengths
              4. liftOver moves every test position to the position that the list of changes
                 gives for it; the base there is the old base, or at a substitution the
                 alternative; a deleted base is not moved at all
              5. the runs of N of the old reference, moved by liftOver, are the runs of N of
                 the new reference
              --moved gets one row per change with where it is in the new reference (start and
              end, 0-based and half open, of the bases that replace the old ones: for a
              deletion they are equal).
              The script ends with an error if a check fails.
"""
import argparse
import gzip
import sys
from collections import defaultdict

import numpy as np


def read_changes(path):
    """-> sequence -> list of (start, end, new bases, pos, ref, alt): the bases start..end-1
    (0-based) of the old sequence are replaced by the new bases. In order, and checked: no two
    changes replace the same base, no two length changes are at one position."""
    changes = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 6)
            seq, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
            if len(ref) == 1 and len(alt) == 1:
                start, end, new = pos - 1, pos, alt
            elif ref[0] == alt[0] and min(len(ref), len(alt)) == 1:
                start, end, new = pos, pos - 1 + len(ref), alt[1:]
            else:
                sys.exit(f"{seq}:{pos} {ref}>{alt} is not in its shortest form")
            changes[seq].append((start, end, new.encode(), pos, ref, alt))
    for seq, rows in changes.items():
        rows.sort(key=lambda r: (r[0], r[1]))
        for before, after in zip(rows[:-1], rows[1:]):
            if after[0] < before[1] or (after[0] == before[0] and after[1] == before[1]):
                sys.exit(f"{seq}: the changes at {before[3]} and {after[3]} touch the same bases")
    return changes


def read_fasta(path):
    """-> names in order, name -> sequence (bytes, as in the file)."""
    with open(path, "rb") as fh:
        data = fh.read()
    names, seqs = [], {}
    for record in data.split(b">")[1:]:
        header, _, body = record.partition(b"\n")
        name = header.split()[0].decode()
        names.append(name)
        seqs[name] = body.replace(b"\n", b"")
    return names, seqs


def read_bed(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        rows.append((f[0], int(f[1]), int(f[2])) + tuple(f[3:4]))
    return rows


ap = argparse.ArgumentParser()
sub = ap.add_subparsers(dest="mode", required=True)
p = sub.add_parser("positions")
p.add_argument("--vcf", required=True)
p.add_argument("--old-fai", required=True)
p.add_argument("--every", type=int, required=True)
p.add_argument("--positions", required=True)
c = sub.add_parser("check")
c.add_argument("--vcf", required=True)
c.add_argument("--old-fa", required=True)
c.add_argument("--new-fa", required=True)
c.add_argument("--new-fai", required=True)
c.add_argument("--positions", required=True)
c.add_argument("--lifted", required=True)
c.add_argument("--unmapped", required=True)
c.add_argument("--old-n", required=True)
c.add_argument("--new-n", required=True)
c.add_argument("--lifted-n", required=True)
c.add_argument("--moved", required=True)
c.add_argument("--checks", required=True)
a = ap.parse_args()
changes = read_changes(a.vcf)

if a.mode == "positions":
    fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.old_fai))}
    n = 0
    with open(a.positions, "w") as out:
        for seq in fai:
            if seq not in changes:
                continue
            near = [np.arange(max(0, s - 1), min(fai[seq], e + 1)) for s, e, *_ in changes[seq]]
            x = np.unique(np.concatenate([np.arange(0, fai[seq], a.every)] + near))
            out.write("".join(f"{seq}\t{i}\t{i + 1}\t{i}\n" for i in x))
            n += len(x)
    print(f"{n:,} test positions on {len(changes):,} sequences")
    sys.exit(0)

# ------------------------------------------------------------------------------------------ check
old_names, old = read_fasta(a.old_fa)
new_names, new = read_fasta(a.new_fa)
lines, failed = [], []


def report(ok, text):
    lines.append(f"{'PASS' if ok else 'FAIL'}  {text}")
    if not ok:
        failed.append(text)


# 1 and 2: the sequences
same_made = same_length = unchanged = 0
n_changes = inserted = deleted = substituted = 0
maps = {}
with open(a.moved, "w") as moved:
    moved.write("seq\tpos\tref\talt\tnew_start\tnew_end\n")
    for seq in old_names:
        if seq not in changes:
            unchanged += old[seq] == new.get(seq)
            continue
        rows, source = changes[seq], old[seq]
        pieces, at, shift = [], 0, 0
        starts, ends, shifts_before, shifts_after = [], [], [], []
        for start, end, bases, pos, ref, alt in rows:
            if source[pos - 1:pos - 1 + len(ref)].upper() != ref.upper().encode():
                sys.exit(f"{seq}:{pos}: the reference does not have {ref}")
            pieces += [source[at:start], bases]
            moved.write(f"{seq}\t{pos}\t{ref}\t{alt}\t{start + shift}\t{start + shift + len(bases)}\n")
            starts.append(start)
            ends.append(end)
            shifts_before.append(shift)
            shift += len(bases) - (end - start)
            shifts_after.append(shift)
            at = end
            n_changes += 1
            inserted += max(0, len(bases) - (end - start))
            deleted += max(0, (end - start) - len(bases))
            substituted += len(bases) == end - start
        made = b"".join(pieces + [source[at:]])
        same_made += made == new.get(seq)
        same_length += len(new.get(seq, b"")) == len(source) + shift
        maps[seq] = (np.array(starts), np.array(ends), np.array(shifts_before), np.array([0] + shifts_after),
                     np.array([len(r[2]) for r in rows]), [r[2] for r in rows])
report(same_made == len(changes),
       f"made a second time by this script, {same_made:,} of the {len(changes):,} sequences with a change are, base for base, "
       f"the sequences that bcftools consensus wrote ({n_changes:,} changes: {substituted:,} substitutions, "
       f"{inserted:,} bases inserted, {deleted:,} bases deleted)")
report(same_length == len(changes),
       f"{same_length:,} of {len(changes):,} of them have the new length that the changes give: old length + bases inserted - bases deleted")
report(unchanged == len(old_names) - len(changes),
       f"{unchanged:,} of the {len(old_names) - len(changes):,} sequences without a change are the same in the old and the new reference")

# 3: names, order, index
new_fai = [(f[0], int(f[1])) for f in (line.split("\t") for line in open(a.new_fai))]
report(new_names == old_names, f"the new reference has the same {len(old_names):,} sequences in the same order")
report(new_fai == [(s, len(new[s])) for s in new_names], "the index of the new reference (.fai) has the length of every sequence")
report(sum(len(s) for s in new.values()) == sum(len(s) for s in old.values()) + inserted - deleted,
       f"bases in all: {sum(len(s) for s in old.values()):,} before, {sum(len(s) for s in new.values()):,} after "
       f"(+{inserted:,} -{deleted:,})")

# 4: the chain file, with liftOver
tested = read_bed(a.positions)
lifted = {(r[0], int(r[3])): (r[0], r[1]) for r in read_bed(a.lifted)}
unmapped = {(r[0], int(r[3])) for r in read_bed(a.unmapped)}
report(len(lifted) + len(unmapped) == len(tested) and not (set(lifted) & unmapped),
       f"liftOver answered for every one of the {len(tested):,} test positions: {len(lifted):,} moved, {len(unmapped):,} not moved")
by_seq = defaultdict(list)
for seq, x, _, _ in tested:
    by_seq[seq].append(x)
n_moved = n_deleted = n_substituted = wrong_place = wrong_base = wrong_deleted = 0
for seq, xs in by_seq.items():
    starts, ends, before, after, sizes, bases = maps[seq]
    x = np.array(xs)
    i = np.searchsorted(starts, x, side="right") - 1                      # the last change that starts at or before x
    inside = (i >= 0) & (x < ends[np.maximum(i, 0)])                      # x is one of the bases that it replaces
    is_deleted = inside & (sizes[np.maximum(i, 0)] == 0)
    expected = np.where(inside, x + before[np.maximum(i, 0)], x + after[np.searchsorted(ends, x, side="right")])
    source, target = old[seq], new[seq]
    for k in range(len(x)):
        key = (seq, int(x[k]))
        if is_deleted[k]:
            n_deleted += 1
            wrong_deleted += key not in unmapped
            continue
        got = lifted.get(key)
        if got is None or got != (seq, int(expected[k])):
            wrong_place += 1
            continue
        if inside[k]:
            n_substituted += 1
            base = bases[i[k]]
        else:
            n_moved += 1
            base = source[x[k]:x[k] + 1]
        wrong_base += target[expected[k]:expected[k] + 1] != base
report(wrong_place == 0, f"liftOver moves every test position that is not deleted to the position that the list of changes gives "
                         f"({n_moved + n_substituted:,} positions; {wrong_place:,} elsewhere or not moved)")
report(wrong_base == 0, f"the base there is the old base ({n_moved:,} positions), or at a substitution the alternative "
                        f"({n_substituted:,} positions); {wrong_base:,} are not")
report(wrong_deleted == 0, f"liftOver does not move a deleted base ({n_deleted:,} positions; {wrong_deleted:,} were moved)")

# 5: the runs of N
old_n, new_n, lifted_n = read_bed(a.old_n), read_bed(a.new_n), read_bed(a.lifted_n)
report(sorted(r[:3] for r in lifted_n) == sorted(r[:3] for r in new_n) and len(lifted_n) == len(old_n),
       f"the {len(old_n):,} runs of N of the old reference, moved by liftOver, are the {len(new_n):,} runs of N of the new reference "
       f"({sum(r[2] - r[1] for r in new_n):,} bases)")

with open(a.checks, "w") as out:
    out.write("Checks of the corrected reference and of its chain file (scripts/correction_check.py)\n")
    out.write("=====================================================================================\n\n")
    out.write("\n".join(lines) + "\n\n")
    out.write(f"{len(lines) - len(failed)} of {len(lines)} checks passed\n")
print("\n".join(lines))
if failed:
    sys.exit(f"{len(failed)} checks failed")
