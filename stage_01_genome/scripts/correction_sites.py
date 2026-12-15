#!/usr/bin/env python3
"""The correction of the reference: the rule, applied to the sites of the pileup.

Run by stage_01_genome/Snakefile (rule cor_sites) on the pileups of the correction (rules
cor_pileup_merge and cor_org_merge). It decides nothing: the rule and its numbers come from the
config (`correction`), where the date of the decision is written down. Everything here is
inferred from short reads; `changed` means that the reads pass the rule, not that the reference
is known to be wrong.

Words (the same as in scripts/disagreement_sites.py)
  site             one listed record of bcftools mpileup. A substitution and an insertion or
                   deletion at the same position are two sites
  reads            the reads that bcftools counted at the site (AD)
  the alternative  the allele, other than the reference, that most reads show
  not_reference    reads that do not show the reference / reads
  one_alternative  reads that show the alternative / reads
  kind             substitution; or, for an insertion or deletion, by its shortest repeating unit
                   and how often the reference repeats that unit at the site: `run of one base`
                   (unit of 1 base, at least --min-run copies), `short repeat` (unit of 2 to 6
                   bases, at least --min-repeats copies), `other indel`
  depth of a site  the reads counted as a base at its position. For a substitution that is `reads`.
                   For an insertion or deletion it is the depth of the base before it (the
                   substitution record of the same position, scripts/correction_pileup.sh):
                   fewer reads are counted for or against a length change than cover the place
  usual depth      the median depth of the positions that are not N: of the chromosomes, for
                   every sequence of a haplotype; of the sequence itself, for an organelle
  relative depth   depth of the site / usual depth
  group            where the site is: `chromosomes` (a chromosome, outside the stretches that are
                   masked or excluded), `stretches` (inside one), `unplaced` (an unplaced sequence
                   of a haplotype), or the class of an organelle

The rule: a site is changed to its alternative if
  not_reference >= --min-not-reference percent, and
  one_alternative >= --min-one-alternative percent, and no other allele has as many reads, and
  its kind is one of --kinds, and
  --depth-low <= relative depth <= --depth-high.
A site at which the reference is N is not a site of the correction: an N is a gap or a masked
base, not a base that the reads can disagree with. Such sites are counted (`reference is N`).
Changes that touch the same bases of the reference are taken out afterwards (rule cor_changes).

Outputs
  --sites   every site with not_reference of at least --table-min-not-reference percent, with the
            numbers above, what each branch shows, and `outcome`: `passes`, or the first test
            that the site fails, in the order of the rule
  --vcf     the sites that pass, as a VCF file with the numbers in INFO
  --funnel  per part (haplotypes, organelles) and kind: how many sites are left after each test
  --units   the usual depth of each part or sequence
"""
import argparse
import gzip
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--haplotype-pileup", required=True, help="stem of .bcf, .depth.tsv.gz and .beside.tsv.gz")
ap.add_argument("--organelle-pileup", required=True)
ap.add_argument("--reference", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--stretches", required=True, help="BED of the stretches that are masked or excluded")
ap.add_argument("--min-not-reference", type=float, required=True)
ap.add_argument("--min-one-alternative", type=float, required=True)
ap.add_argument("--depth-low", type=float, required=True)
ap.add_argument("--depth-high", type=float, required=True)
ap.add_argument("--kinds", required=True, help="kinds that are changed, separated by commas")
ap.add_argument("--min-run", type=int, required=True)
ap.add_argument("--min-repeats", type=int, required=True)
ap.add_argument("--branch-min-reads", type=int, required=True)
ap.add_argument("--branch-share", type=float, required=True)
ap.add_argument("--table-min-not-reference", type=float, required=True)
ap.add_argument("--sites", required=True)
ap.add_argument("--vcf", required=True)
ap.add_argument("--funnel", required=True)
ap.add_argument("--units", required=True)
a = ap.parse_args()
KINDS = [k.strip() for k in a.kinds.split(",")]
ALL_KINDS = ["substitution", "run of one base", "short repeat", "other indel"]
if any(k not in ALL_KINDS for k in KINDS):
    sys.exit(f"--kinds must be among: {', '.join(ALL_KINDS)}")

seq_class = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.sequence_classes))
fai_order = [line.split("\t")[0] for line in open(a.fai)]
fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.fai))}


def read_bed(path):
    d = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and not line.startswith("#"):
            d[f[0]].append((int(f[1]), int(f[2])))
    return {s: sorted(v) for s, v in d.items()}


n_runs, stretches = read_bed(a.n_bed), read_bed(a.stretches)
n_bp = {s: sum(e - b for b, e in v) for s, v in n_runs.items()}
stretch_starts = {s: [b for b, _ in v] for s, v in stretches.items()}


def in_stretch(seq, pos):
    v = stretches.get(seq)
    if not v:
        return False
    i = int(np.searchsorted(stretch_starts[seq], pos, side="left")) - 1      # the last stretch with start < pos (1-based pos)
    return i >= 0 and v[i][1] >= pos


def group_of(seq, pos):
    c = seq_class.get(seq, "")
    if c.endswith(":chromosome"):
        return "stretches" if in_stretch(seq, pos) else "chromosomes"
    if c.endswith(":unplaced"):
        return "unplaced"
    return c


def query(bcf, fmt, include=None):
    cmd = ["bcftools", "query", "-f", fmt] + (["-i", include] if include else []) + [bcf]
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)


def weighted_median(depths, counts, zero):
    """Median depth when `zero` more positions have depth 0."""
    order = np.argsort(depths)
    d, c = np.concatenate([[0], np.asarray(depths)[order]]), np.concatenate([[zero], np.asarray(counts)[order]])
    cum = np.cumsum(c)
    return float(d[np.searchsorted(cum, cum[-1] / 2)])


# --------------------------------------------------------------------------- the usual depth
PARTS = [("haplotypes", a.haplotype_pileup), ("organelles", a.organelle_pileup)]
unit_of, unit_rows, samples = {}, [], None
for part, stem in PARTS:
    names = subprocess.run(["bcftools", "query", "-l", f"{stem}.bcf"], capture_output=True, text=True, check=True).stdout.split()
    if samples is not None and names != samples:
        sys.exit("the two pileups do not have the same samples")
    samples = names
    by_seq = defaultdict(lambda: ([], []))
    with gzip.open(f"{stem}.depth.tsv.gz", "rt") as fh:
        for line in fh:
            s, d, n = line.rstrip("\n").split("\t")
            by_seq[s][0].append(int(d))
            by_seq[s][1].append(int(n))
    if part == "haplotypes":
        chrom = [s for s, c in seq_class.items() if c.endswith(":chromosome")]
        depths = np.concatenate([by_seq[s][0] for s in chrom if s in by_seq])
        counts = np.concatenate([by_seq[s][1] for s in chrom if s in by_seq])
        length = sum(fai[s] - n_bp.get(s, 0) for s in chrom)
        unit = weighted_median(depths, counts, length - int(counts.sum()))
        if unit <= 0:
            sys.exit("the usual depth of the chromosomes is 0")
        unit_rows.append(("haplotypes", "the chromosomes", len(chrom), length, unit))
        for s, c in seq_class.items():
            if c.endswith(":chromosome") or c.endswith(":unplaced"):
                unit_of[s] = unit
    else:
        for s in sorted(by_seq, key=fai_order.index):
            length = fai[s] - n_bp.get(s, 0)
            unit = weighted_median(by_seq[s][0], by_seq[s][1], length - int(sum(by_seq[s][1])))
            if unit <= 0:
                sys.exit(f"the usual depth of {s} is 0")
            unit_rows.append(("organelles", s, 1, length, unit))
            unit_of[s] = unit
with open(a.units, "w") as out:
    out.write("part\tsequences\tnumber_of_sequences\tpositions_not_n\tusual_depth\n")
    for r in unit_rows:
        out.write("\t".join(map(str, r)) + "\n")

# ------------------------------------------------------------------- the reference, for the kinds
present = set(unit_of)
reference, name, chunks = {}, None, []
with open(a.reference, "rb") as fh:
    for raw in fh:
        if raw.startswith(b">"):
            if name in present:
                reference[name] = b"".join(chunks).upper()
            if len(reference) == len(present):
                name = None
                break
            name, chunks = raw[1:].split()[0].decode(), []
        elif name in present:
            chunks.append(raw.rstrip(b"\n"))
    if name in present:
        reference[name] = b"".join(chunks).upper()


def shortest_unit(s):
    n = len(s)
    for k in range(1, n + 1):
        if n % k == 0 and s[:k] * (n // k) == s:
            return s[:k]
    return s


def copies(seq, start, unit):
    """How often `unit` is repeated in the reference from the 0-based index `start`."""
    ref, k, n, i = reference[seq], len(unit), 0, start
    u = unit.encode()
    while ref[i:i + k] == u:
        n += 1
        i += k
    return n


def kind_of(seq, pos, ref, alt, indel):
    """-> kind, type, length of the change, unit, copies of the unit in the reference."""
    if not indel:
        return "substitution", "substitution", 0, "", 0
    change = len(alt) - len(ref)
    typ = "insertion" if change > 0 else "deletion"
    moved = alt[1:1 + change] if change > 0 else ref[1:1 - change]
    unit = shortest_unit(moved)
    n = copies(seq, pos, unit)          # the base after the anchor has the 0-based index pos
    if len(unit) == 1 and n >= a.min_run:
        kind = "run of one base"
    elif 2 <= len(unit) <= 6 and n >= a.min_repeats:
        kind = "short repeat"
    else:
        kind = "other indel"
    return kind, typ, abs(change), unit, n


# ------------------------------------------------------------------------------------ the sites
TESTS = ["reference not N", "not_reference", "one_alternative", "kind", "depth beside", "depth low", "depth high"]
FAILS = {"reference not N": "reference is N",
         "not_reference": f"not_reference under {a.min_not_reference:g}%",
         "one_alternative": f"one_alternative under {a.min_one_alternative:g}%, or another allele has as many reads",
         "kind": "kind is not changed", "depth beside": "no depth beside the site",
         "depth low": f"relative depth under {a.depth_low:g}", "depth high": f"relative depth over {a.depth_high:g}"}
funnel = defaultdict(Counter)        # (part, kind) -> stage -> sites
cols = ["part", "seq", "pos", "group", "kind", "type", "length", "unit", "copies_in_reference", "ref", "alt", "reads", "ref_reads",
        "alt_reads", "not_reference_pct", "one_alternative_pct", "depth", "usual_depth", "relative_depth", "pattern",
        "branches_keep_reference", "outcome"]
passing = []
with gzip.open(a.sites, "wt") as out:
    out.write("\t".join(cols) + "\n")
    for part, stem in PARTS:
        beside = {}
        with gzip.open(f"{stem}.beside.tsv.gz", "rt") as fh:
            for line in fh:
                s, p_, d = line.rstrip("\n").split("\t")
                beside[(s, int(p_))] = None if d == "NA" else int(d)
        p = query(f"{stem}.bcf", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/INDEL\t%INFO/AD[\t%AD]\n",
                  f"(SUM(INFO/AD)-INFO/AD[0])/SUM(INFO/AD) >= {a.table_min_not_reference / 100}")
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            seq, pos, ref, alts, indel = f[0], int(f[1]), f[2], f[3].split(","), f[4] == "1"
            if seq not in unit_of:
                continue
            ad = [int(x) for x in f[5].split(",")]
            named = [i for i, alt in enumerate(alts, start=1) if alt != "<*>"]
            if not named:
                continue
            top = max(named, key=lambda i: ad[i])
            reads = sum(ad)
            tie = any(ad[i] == ad[top] for i in named if i != top)
            alt = alts[top - 1]
            kind, typ, length, unit, n = kind_of(seq, pos, ref, alt, indel)
            depth = beside.get((seq, pos)) if indel else reads
            usual = unit_of[seq]
            rel = None if depth is None else depth / usual
            letters = []
            for x in f[6:]:
                v = [int(y) if y != "." else 0 for y in x.split(",")]
                d = sum(v)
                b_alt = v[top] if top < len(v) else 0
                letters.append("-" if d < a.branch_min_reads else "A" if b_alt >= a.branch_share * d
                               else "R" if v[0] >= a.branch_share * d else "M")
            pattern = "".join(letters)
            failed = None
            key = (part, kind)
            funnel[key]["listed"] += 1
            for test in TESTS:
                ok = {"reference not N": "N" not in ref.upper(),
                      "not_reference": 100 * (reads - ad[0]) >= a.min_not_reference * reads,
                      "one_alternative": 100 * ad[top] >= a.min_one_alternative * reads and not tie,
                      "kind": kind in KINDS,
                      "depth beside": depth is not None,
                      "depth low": rel is not None and rel >= a.depth_low,
                      "depth high": rel is not None and rel <= a.depth_high}[test]
                if not ok:
                    failed = test
                    break
                funnel[key][test] += 1
            outcome = "passes" if failed is None else FAILS[failed]
            row = [part, seq, pos, group_of(seq, pos), kind, typ, length, unit, n, ref, alt, reads, ad[0], ad[top],
                   round(100 * (reads - ad[0]) / reads, 3), round(100 * ad[top] / reads, 3), "" if depth is None else depth,
                   f"{usual:g}", "" if rel is None else round(rel, 3), pattern, pattern.count("R"), outcome]
            out.write("\t".join(map(str, row)) + "\n")
            if failed is None:
                passing.append(row)
        if p.wait() != 0:
            sys.exit(f"bcftools query failed on {stem}.bcf")

stages = ["listed"] + TESTS
with open(a.funnel, "w") as out:
    out.write("part\tkind\t" + "\t".join(
        ["sites_listed"] + [f"left_after_{t.replace(' ', '_')}" for t in TESTS]) + "\n")
    for part, _ in PARTS:
        for kind in ALL_KINDS:
            out.write(f"{part}\t{kind}\t" + "\t".join(str(funnel[(part, kind)][s]) for s in stages) + "\n")

# ------------------------------------------------------------------- the sites that pass, as VCF
rank = {s: i for i, s in enumerate(fai_order)}
passing.sort(key=lambda r: (rank[r[1]], r[2], r[9], r[10]))
ix = {c: i for i, c in enumerate(cols)}
with open(a.vcf, "w") as out:
    out.write("##fileformat=VCFv4.2\n")
    out.write(f"##source=stage_01_genome/scripts/correction_sites.py: not_reference >= {a.min_not_reference:g}%, "
              f"one_alternative >= {a.min_one_alternative:g}%, relative depth {a.depth_low:g} to {a.depth_high:g}, "
              f"kinds {', '.join(KINDS)}\n")
    for s in fai_order:
        if s in unit_of:
            out.write(f"##contig=<ID={s},length={fai[s]}>\n")
    for tag, number, typ, text in [
            ("KIND", "1", "String", "Kind of site: substitution, run_of_one_base or other_indel"),
            ("TYPE", "1", "String", "substitution, insertion or deletion"),
            ("LEN", "1", "Integer", "Bases inserted or deleted"),
            ("UNIT", "1", "String", "Shortest repeating unit of the inserted or deleted bases"),
            ("COPIES", "1", "Integer", "Copies of the unit in the reference at the site: for a run of one base, its length"),
            ("READS", "1", "Integer", "Reads counted at the site"),
            ("REFREADS", "1", "Integer", "Reads that show the reference"),
            ("ALTREADS", "1", "Integer", "Reads that show the alternative"),
            ("NOTREF", "1", "Float", "Percent of the reads that do not show the reference"),
            ("ONEALT", "1", "Float", "Percent of the reads that show the alternative"),
            ("DEPTH", "1", "Integer", "Depth of the site: reads counted as a base at its position"),
            ("RELDEPTH", "1", "Float", "Depth of the site relative to the usual depth of its sequence"),
            ("GROUP", "1", "String", "chromosomes, stretches (masked or excluded), unplaced, or the class of an organelle"),
            ("BRANCHES", "1", "String", "One letter per branch: A agrees with the alternative, R keeps the reference, M mixed, - too few reads"),
            ("KEEPREF", "1", "Integer", "Branches that keep the reference")]:
        out.write(f"##INFO=<ID={tag},Number={number},Type={typ},Description=\"{text}\">\n")
    out.write(f"##branches={','.join(samples)}\n")
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for r in passing:
        g = lambda c: r[ix[c]]
        info = [f"KIND={g('kind').replace(' ', '_')}", f"TYPE={g('type')}", f"LEN={g('length')}"]
        if g("unit"):
            info += [f"UNIT={g('unit')}", f"COPIES={g('copies_in_reference')}"]
        info += [f"READS={g('reads')}", f"REFREADS={g('ref_reads')}", f"ALTREADS={g('alt_reads')}", f"NOTREF={g('not_reference_pct')}",
                 f"ONEALT={g('one_alternative_pct')}", f"DEPTH={g('depth')}", f"RELDEPTH={g('relative_depth')}", f"GROUP={g('group')}",
                 f"BRANCHES={g('pattern')}", f"KEEPREF={g('branches_keep_reference')}"]
        out.write(f"{g('seq')}\t{g('pos')}\t.\t{g('ref')}\t{g('alt')}\t.\tPASS\t{';'.join(info)}\n")
print(f"sites written: see {a.sites}; passing: {len(passing):,}")
