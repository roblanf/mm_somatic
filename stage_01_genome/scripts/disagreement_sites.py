#!/usr/bin/env python
"""Where the reads disagree with the reference, position by position: the tables.

Run by stage_01_genome/Snakefile (rule dis_sites) on the output of the pileups (rule
dis_pileup_merge): one BCF file per setting of the read filters with the positions where reads
disagree with the reference, and one table per setting of positions by depth. Nothing here changes
the genome, and nothing here names a sequence, a branch or a position.

Words used below
  site             one record of bcftools mpileup that was listed: a position where enough reads do
                   not show the reference. A substitution and an indel at the same position are two
                   sites
  reads            the reads that bcftools counted at the site (AD): after the read filters of the
                   setting, without duplicates, bases below the base quality of the setting, and
                   one of two overlapping bases of a read pair
  the alternative  the allele, other than the reference, that most reads show
  share, two ways  `not_reference`: reads that do not show the reference / reads
                   `one_alternative`: reads that show the alternative / reads
                   The two differ where the reads that disagree with the reference do not agree
                   with each other, which is common at length changes in repeats
  kind             substitution; or, for an indel, by what is inserted or deleted (its shortest
                   repeating unit) and how often the reference repeats that unit at the site:
                   `run of one base` (unit of 1 base, at least --min-run copies in the reference),
                   `short repeat` (unit of 2 to 6 bases, at least --min-repeats copies),
                   `other indel`
  group            where the site is: `chromosomes` (a chromosome of a haplotype, outside the
                   stretches that are masked or excluded), `stretches` (inside one), `unplaced`
                   (an unplaced contig of a haplotype), or the class of the sequence
  single-copy depth  the median number of reads over the positions of the chromosomes (positions
                   that are N left out) under the central setting
  a branch judges a site  if it has at least k reads there. It `agrees` with the alternative if the
                   share of its reads that show the alternative is at least y, `keeps the reference`
                   if the share that show the reference is at least y, and is `mixed` otherwise.
                   k and y are --branch-min-reads and --branch-share in the fixed columns, and are
                   varied in the tables of cutoffs
  pattern          one letter per branch, in the order of the samples: A agrees with the
                   alternative, R keeps the reference, M mixed, - too few reads

Output
  --sites          one row per site of the central setting (all groups, every share): position,
                   kind, the counts, the two shares, per branch the reads and the reads that show
                   the alternative, and the pattern
  --candidates     the rows of --sites with a share (not_reference) of at least --candidate-share
  --by-share       sites by share, in classes of 1%, per setting, group, kind and way of counting.
                   The central setting is there twice: on every chunk, and on the sample of chunks
                   (--sample-chunks) on which the other settings were run
  --cutoffs        central setting: sites with a share at or above each cutoff, per group and kind,
                   under each way of counting; and the same when the branches are asked too, for
                   every k in --branch-reads-tried and y in --branch-shares-tried
  --bands          central setting: the sites in bands of share, by kind, by what the branches say,
                   by depth and by distance to the next site of the same band or a higher one
  --settings-table one row per setting, all on the sample of chunks: positions by depth, and
                   sites in classes of share
  --patterns       central setting: the sites where every branch that judges is A or R and both
                   occur ("the branches differ"), by pattern
  --two-shares     central setting, chromosomes: sites by kind and by both shares at once (the
                   share of reads that do not show the reference, and the share that show one
                   alternative), in the same bands as --bands-table plus `under` the lowest
                   (--settings-table also holds, per setting, the clean differences among
                   branches: substitutions at which every branch judges and each agrees or keeps
                   the reference under the central setting; how many a setting still lists, and
                   the reads it counts at them. They are the sites whose reads a filter should keep)
  --runs           central setting, length changes in runs of one base: by length of the run in the
                   reference, the number of such runs in the chromosomes (outside the stretches)
                   and the sites in classes of share
  --summary        the numbers in words
"""
import argparse
import bisect
import gzip
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--pileup-dir", required=True, help="folder with <setting>.bcf and <setting>.depth.tsv.gz")
ap.add_argument("--settings", required=True, help="table of the settings (rule dis_settings)")
ap.add_argument("--reference", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--n-bed", required=True, help="the runs of N in the reference")
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--stretches", required=True, help="BED of the stretches that are masked or excluded")
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--sample-chunks", required=True, help="the chunks on which every setting was run: id, region")
ap.add_argument("--central-sample-depth", required=True, help="positions by depth of the central setting on those chunks")
ap.add_argument("--min-run", type=int, required=True)
ap.add_argument("--min-repeats", type=int, required=True)
ap.add_argument("--branch-min-reads", type=int, required=True)
ap.add_argument("--branch-share", type=float, required=True)
ap.add_argument("--branch-reads-tried", type=int, nargs="+", required=True)
ap.add_argument("--branch-shares-tried", type=float, nargs="+", required=True)
ap.add_argument("--candidate-share", type=float, required=True)
ap.add_argument("--bands", type=float, nargs="+", required=True, help="lower ends of the bands of share (%%)")
ap.add_argument("--depth-low", type=float, required=True, help="relative depth below this is `low`")
ap.add_argument("--depth-high", type=float, required=True, help="relative depth above this is `high`")
ap.add_argument("--near-bp", type=int, nargs="+", required=True, help="classes of distance to the next site")
ap.add_argument("--top-patterns", type=int, required=True)
ap.add_argument("--sites", required=True)
ap.add_argument("--candidates", required=True)
ap.add_argument("--by-share", required=True)
ap.add_argument("--cutoffs", required=True)
ap.add_argument("--bands-table", required=True)
ap.add_argument("--settings-table", required=True)
ap.add_argument("--patterns", required=True)
ap.add_argument("--runs", required=True)
ap.add_argument("--two-shares", required=True)
ap.add_argument("--summary", required=True)
a = ap.parse_args()

settings = pd.read_csv(a.settings, sep="\t", dtype=str, keep_default_na=False)
central = settings.setting[settings.varied == "central"].iloc[0]
seq_class = dict(line.rstrip("\n").split("\t") for line in open(a.sequence_classes))
fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.fai))}


def read_bed(path):
    by = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        by[f[0]].append((int(f[1]), int(f[2])))
    return {s: sorted(v) for s, v in by.items()}


stretches = read_bed(a.stretches)
stretch_starts = {s: [x[0] for x in v] for s, v in stretches.items()}
n_runs = read_bed(a.n_bed)
n_bp = {s: sum(e - b for b, e in v) for s, v in n_runs.items()}


sample = defaultdict(list)       # the chunks on which every setting was run: sequence -> (first, last), 1-based
for line in open(a.sample_chunks):
    region = line.rstrip("\n").split("\t")[1]
    seq_, _, span = region.rpartition(":")
    first, last = span.split("-")
    sample[seq_].append((int(first), int(last)))
sample = {s: sorted(v) for s, v in sample.items()}
sample_starts = {s: [x[0] for x in v] for s, v in sample.items()}


def in_sample(seq, pos):
    v = sample.get(seq)
    if not v:
        return False
    i = bisect.bisect_right(sample_starts[seq], pos) - 1
    return i >= 0 and v[i][1] >= pos


def in_stretch(seq, pos):
    """pos is 1-based."""
    v = stretches.get(seq)
    if not v:
        return False
    i = bisect.bisect_right(stretch_starts[seq], pos - 1) - 1
    return i >= 0 and v[i][1] >= pos


def group_of(seq, pos):
    c = seq_class.get(seq, "unknown")
    part, _, rest = c.partition(":")
    if part in a.haplotypes:
        if rest == "chromosome":
            return "stretches" if in_stretch(seq, pos) else "chromosomes"
        return "unplaced"
    return c


def sequence_group(seq):
    """Group of a whole sequence, for the positions by depth (the stretches are not set apart there)."""
    c = seq_class.get(seq, "unknown")
    part, _, rest = c.partition(":")
    if part in a.haplotypes:
        return "chromosomes" if rest == "chromosome" else "unplaced"
    return c


def query(setting, fmt):
    cmd = ["bcftools", "query", "-f", fmt, f"{a.pileup_dir}/{setting}.bcf"]
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)


samples = subprocess.run(["bcftools", "query", "-l", f"{a.pileup_dir}/{central}.bcf"], capture_output=True, text=True,
                         check=True).stdout.split()

# ------------------------------------------------------------------- the reference, for the kinds
present = set()
p = query(central, "%CHROM\n")
for line in p.stdout:
    present.add(line.rstrip("\n"))
p.wait()
reference = {}
name, chunks = None, []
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


def share_class(part, whole):
    """Share in whole percent, rounded down; 100 only if every read is in `part`."""
    return 100 * part // whole


# ------------------------------------------------------------------ positions by depth, per setting
def depth_table(setting, path=None):
    t = pd.read_csv(path or f"{a.pileup_dir}/{setting}.depth.tsv.gz", sep="\t", header=None, names=["seq", "depth", "positions"])
    t["group"] = t.seq.map(sequence_group)
    return t


lengths = defaultdict(int)     # positions that are not N, per group of sequences that were piled up
central_depth = depth_table(central)
for s in central_depth.seq.unique():
    lengths[sequence_group(s)] += fai[s] - n_bp.get(s, 0)
# the pileup covers whole sequences of the listed parts: every sequence of those classes counts,
# also one without any read
piled_classes = {seq_class[s] for s in central_depth.seq.unique()}
lengths = defaultdict(int)
for s, c in seq_class.items():
    if c in piled_classes:
        lengths[sequence_group(s)] += fai[s] - n_bp.get(s, 0)


def weighted_median(depths, counts, zero):
    """Median depth when `zero` more positions have depth 0."""
    order = np.argsort(depths)
    d, c = np.concatenate([[0], np.asarray(depths)[order]]), np.concatenate([[zero], np.asarray(counts)[order]])
    cum = np.cumsum(c)
    return float(d[np.searchsorted(cum, cum[-1] / 2)])


# positions that are not N in the sample of chunks, per group of sequences
sample_lengths = defaultdict(int)
for s_, spans in sample.items():
    for first, last in spans:
        n_inside = sum(max(0, min(e, last) - max(b, first - 1)) for b, e in n_runs.get(s_, []))
        sample_lengths[sequence_group(s_)] += last - first + 1 - n_inside

g = central_depth[central_depth.group == "chromosomes"].groupby("depth").positions.sum()
single = weighted_median(g.index.to_numpy(), g.to_numpy(), lengths["chromosomes"] - int(g.sum()))
if single <= 0:
    sys.exit("single-copy depth is 0")

# --------------------------------------------------------------------------- the central setting
K_TRIED = sorted(a.branch_reads_tried)
rows = []
p = query(central, "%CHROM\t%POS\t%REF\t%ALT\t%INFO/INDEL\t%INFO/AD\t%INFO/ADF\t%INFO/ADR\t%INFO/IMF[\t%AD]\n")
for line in p.stdout:
    f = line.rstrip("\n").split("\t")
    seq, pos, ref, alts, indel = f[0], int(f[1]), f[2], f[3].split(","), f[4] == "1"
    ad = [int(x) for x in f[5].split(",")]
    real = [i for i, alt in enumerate(alts, start=1) if alt != "<*>"]
    if not real:
        continue
    top = max(real, key=lambda i: ad[i])
    depth = sum(ad)
    kind, typ, length, unit, n = kind_of(seq, pos, ref, alts[top - 1], indel)
    adf, adr = f[6].split(","), f[7].split(",")
    b_depth, b_alt, b_ref, letters = [], [], [], []
    for x in f[9:]:
        v = [int(y) if y != "." else 0 for y in x.split(",")]
        d = sum(v)
        b_depth.append(d)
        b_alt.append(v[top] if top < len(v) else 0)
        b_ref.append(v[0])
        if d < a.branch_min_reads:
            letters.append("-")
        elif b_alt[-1] >= a.branch_share * d:
            letters.append("A")
        elif b_ref[-1] >= a.branch_share * d:
            letters.append("R")
        else:
            letters.append("M")
    row = [seq, pos, group_of(seq, pos), kind, typ, length, unit, n, ref, alts[top - 1], depth, ad[0], ad[top],
           depth - ad[0] - ad[top], round(depth / single, 3), f[8] if indel else "", int(adf[top]), int(adr[top]),
           "".join(letters), ",".join(map(str, b_depth)), ",".join(map(str, b_alt))]
    # the lowest share of the alternative among the branches with at least k reads, and how many those are
    for k in K_TRIED:
        shares = [al / d for al, d in zip(b_alt, b_depth) if d >= k]
        row += [len(shares), round(min(shares), 4) if shares else -1]
    rows.append(row)
p.wait()
cols = ["seq", "pos", "group", "kind", "type", "length", "unit", "copies_in_reference", "ref", "alt", "reads", "ref_reads",
        "alt_reads", "other_reads", "relative_depth", "raw_indel_share", "alt_forward", "alt_reverse", "pattern",
        "branch_reads", "branch_alt_reads"]
for k in K_TRIED:
    cols += [f"branches_with_{k}_reads", f"lowest_branch_share_{k}"]
S = pd.DataFrame(rows, columns=cols)
del rows
S["not_reference_pct"] = (100 * (S.reads - S.ref_reads) / S.reads).round(3)
S["one_alternative_pct"] = (100 * S.alt_reads / S.reads).round(3)
S["class_not_reference"] = [share_class(d - r, d) for d, r in zip(S.reads, S.ref_reads)]
S["class_one_alternative"] = [share_class(al, d) for d, al in zip(S.reads, S.alt_reads)]
S["branches_A"] = S.pattern.str.count("A")
S["branches_R"] = S.pattern.str.count("R")
S["branches_M"] = S.pattern.str.count("M")
S["branches_low"] = S.pattern.str.count("-")


def verdict(r_a, r_r, r_m):
    if r_a + r_r + r_m == 0:
        return "no branch judges"
    if r_m:
        return "some branch mixed"
    if r_a and r_r:
        return "branches differ"
    return "every branch agrees" if r_a else "every branch keeps the reference"


S["branches_say"] = [verdict(x, y, z) for x, y, z in zip(S.branches_A, S.branches_R, S.branches_M)]
S["depth_class"] = np.where(S.relative_depth < a.depth_low, "low", np.where(S.relative_depth > a.depth_high, "high", "normal"))
out_cols = [c for c in S.columns if not c.startswith("class_")]
S[out_cols].to_csv(a.sites, sep="\t", index=False)
S.loc[S.not_reference_pct >= 100 * a.candidate_share, out_cols].to_csv(a.candidates, sep="\t", index=False)

# ------------------------------------------------------------------------- sites by share, all settings
MEASURES = ["not_reference", "one_alternative"]
by_share = []
setting_rows = []
# The central setting is counted twice: on every chunk (for the table of sites by share), and on
# the sample of chunks, on which every other setting was run (for the comparison of the settings).
S["in_sample"] = [in_sample(s_, p_) for s_, p_ in zip(S.seq, S.pos)]
SS = S[S.in_sample]
central_keys = {m: set(zip(SS.seq[SS[f"class_{m}"] >= 90], SS.pos[SS[f"class_{m}"] >= 90], SS.type[SS[f"class_{m}"] >= 90] != "substitution"))
                for m in MEASURES}
full = Counter()
for grp, kind, c1, c2 in zip(S.group, S.kind, S.class_not_reference, S.class_one_alternative):
    full[(grp, kind, "not_reference", c1)] += 1
    full[(grp, kind, "one_alternative", c2)] += 1
for (grp, kind, m, c), n in sorted(full.items()):
    by_share.append((central, "every chunk", grp, kind, m, c, n))
central_sample_depth = depth_table(central, a.central_sample_depth)
# The clean differences among branches: substitutions of the chromosomes at which, under the
# central setting, every branch judges and each either agrees or keeps the reference. When
# the settings are compared, they are the sites whose reads a filter should keep.
CL = SS[(SS.group == "chromosomes") & (SS.kind == "substitution") & (SS.branches_say == "branches differ") & (SS.branches_low == 0)]
clean = {(s_, p_): al for s_, p_, al in zip(CL.seq, CL.pos, CL.alt)}
for setting in settings.setting:
    counts = Counter()
    keys = {m: set() for m in MEASURES}
    cl = dict(listed=0, under_10=0, alt_reads=0, reads=0)
    if setting == central:
        it = zip(SS.seq, SS.pos, SS.group, SS.kind, SS.class_not_reference, SS.class_one_alternative)
        for seq, pos, grp, kind, c1, c2 in it:
            counts[(grp, kind, "not_reference", c1)] += 1
            counts[(grp, kind, "one_alternative", c2)] += 1
        keys = central_keys
        cl = dict(listed=len(CL), under_10=int((CL.class_one_alternative < 10).sum()), alt_reads=int(CL.alt_reads.sum()), reads=int(CL.reads.sum()))
    else:
        p = query(setting, "%CHROM\t%POS\t%REF\t%ALT\t%INFO/INDEL\t%INFO/AD\n")
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            seq, pos, ref, alts, indel = f[0], int(f[1]), f[2], f[3].split(","), f[4] == "1"
            if not in_sample(seq, pos):
                continue
            ad = [int(x) for x in f[5].split(",")]
            real = [i for i, alt in enumerate(alts, start=1) if alt != "<*>"]
            if not real:
                continue
            top = max(real, key=lambda i: ad[i])
            depth = sum(ad)
            kind = kind_of(seq, pos, ref, alts[top - 1], indel)[0]
            grp = group_of(seq, pos)
            c1, c2 = share_class(depth - ad[0], depth), share_class(ad[top], depth)
            counts[(grp, kind, "not_reference", c1)] += 1
            counts[(grp, kind, "one_alternative", c2)] += 1
            if not indel and clean.get((seq, pos)) == alts[top - 1]:
                cl["listed"] += 1
                cl["under_10"] += c2 < 10
                cl["alt_reads"] += ad[top]
                cl["reads"] += depth
            if c1 >= 90:
                keys["not_reference"].add((seq, pos, indel))
            if c2 >= 90:
                keys["one_alternative"].add((seq, pos, indel))
        p.wait()
    for (grp, kind, m, c), n in sorted(counts.items()):
        by_share.append((setting, "sample of chunks", grp, kind, m, c, n))
    # positions by depth, on the sample of chunks
    dt = central_sample_depth if setting == central else depth_table(setting)
    row = dict(settings[settings.setting == setting].iloc[0])
    row["scope"] = "sample of chunks"
    for grp, x in dt.groupby("group"):
        if grp != "chromosomes":
            continue
        length = sample_lengths[grp]
        row["positions_not_n"] = length
        row["positions_with_reads"] = int(x.positions.sum())
        row["mean_reads"] = round(float((x.depth * x.positions).sum()) / length, 2)
        rel = x.depth / single
        row["positions_depth_normal"] = int(x.positions[(rel >= a.depth_low) & (rel <= a.depth_high)].sum())
        row["positions_depth_low"] = int(x.positions[rel < a.depth_low].sum()) + length - int(x.positions.sum())
        row["positions_depth_high"] = int(x.positions[rel > a.depth_high].sum())
    for label, kinds in (("substitutions", ["substitution"]), ("indels", ["run of one base", "short repeat", "other indel"])):
        for m in MEASURES:
            sel = lambda lo, hi: sum(n for (grp, kind, mm, c), n in counts.items()
                                     if grp == "chromosomes" and kind in kinds and mm == m and lo <= c < hi)
            row[f"{label}_{m}_under_10"] = sel(0, 10)
            row[f"{label}_{m}_10_to_50"] = sel(10, 50)
            row[f"{label}_{m}_50_to_90"] = sel(50, 90)
            row[f"{label}_{m}_90_or_more"] = sel(90, 101)
    row["clean_differences"] = len(CL)
    row["clean_differences_listed"] = int(cl["listed"])
    row["clean_differences_listed_under_10"] = int(cl["under_10"])
    row["clean_differences_alt_reads"] = int(cl["alt_reads"])
    row["clean_differences_reads"] = int(cl["reads"])
    for m in MEASURES:
        row[f"sites_90_{m}_also_central"] = len(keys[m] & central_keys[m])
        row[f"sites_90_{m}_not_central"] = len(keys[m] - central_keys[m])
        row[f"sites_90_{m}_central_only"] = len(central_keys[m] - keys[m])
    setting_rows.append(row)
BS = pd.DataFrame(by_share, columns=["setting", "scope", "group", "kind", "measure", "share_pct", "sites"])
BS.to_csv(a.by_share, sep="\t", index=False)
ST = pd.DataFrame(setting_rows)
ST.to_csv(a.settings_table, sep="\t", index=False)

# -------------------------------------------------------------------- cutoffs, central setting
CUTS = list(range(50, 101))
KINDS = ["substitution", "run of one base", "short repeat", "other indel"]
cut_rows = []
for grp, sg in S.groupby("group"):
    for kind in KINDS:
        sk = sg[sg.kind == kind]
        for m in MEASURES:
            cls = sk[f"class_{m}"].to_numpy()
            conditions = [("none", 0, 0.0, np.ones(len(sk), dtype=bool))]
            for k in K_TRIED:
                judged = sk[f"branches_with_{k}_reads"].to_numpy()
                low = sk[f"lowest_branch_share_{k}"].to_numpy()
                for y in a.branch_shares_tried:
                    conditions.append(("every branch", k, y, (judged == len(samples)) & (low >= y)))
            no_r = (sk.branches_R == 0).to_numpy()
            normal = (sk.depth_class == "normal").to_numpy()
            conditions.append(("no branch keeps the reference", a.branch_min_reads, a.branch_share, no_r))
            conditions.append(("depth normal", 0, 0.0, normal))
            conditions.append(("no branch keeps the reference, depth normal", a.branch_min_reads, a.branch_share, no_r & normal))
            for cond, k, y, mask in conditions:
                c = np.bincount(cls[mask], minlength=101)
                at_least = c[::-1].cumsum()[::-1]
                for x in CUTS:
                    cut_rows.append((grp, kind, m, cond, k, y, x, int(at_least[x])))
CT = pd.DataFrame(cut_rows, columns=["group", "kind", "measure", "branch_condition", "branch_min_reads", "branch_min_share",
                                     "share_at_least_pct", "sites"])
CT.to_csv(a.cutoffs, sep="\t", index=False)

# ---------------------------------------------------------------------- bands, central setting
edges = sorted(a.bands)
band_labels = [f"{lo:g} to under {hi:g}" for lo, hi in zip(edges[:-1], edges[1:])] + [f"{edges[-1]:g}"]


def band_of(pct):
    i = bisect.bisect_right(edges, pct) - 1
    return band_labels[i] if i >= 0 else ""


band_rows = []
for m in MEASURES:
    pct = S[f"{m}_pct"].to_numpy()
    S["band"] = [band_of(x) for x in pct]
    B = S[S.band != ""].copy()
    # distance to the next site in the same band or a higher one (any kind), on the same sequence
    B = B.sort_values(["seq", "pos"])
    pos, seqs = B.pos.to_numpy(), B.seq.to_numpy()
    gap = np.full(len(B), 10 ** 12, dtype=np.int64)
    same_next = seqs[1:] == seqs[:-1]
    d = (pos[1:] - pos[:-1]).astype(np.int64)
    gap[:-1] = np.where(same_next, d, gap[:-1])
    gap[1:] = np.minimum(gap[1:], np.where(same_next, d, 10 ** 12))
    near = sorted(a.near_bp)
    B["next_site"] = [next((f"within {n}" for n in near if x <= n), f"over {near[-1]}") for x in gap]
    for keys_, n in B.groupby(["group", "band", "kind", "branches_say", "depth_class", "next_site"]).size().items():
        band_rows.append((m,) + keys_ + (int(n),))
BT = pd.DataFrame(band_rows, columns=["measure", "group", "band_pct", "kind", "branches_say", "depth_class", "next_site", "sites"])
BT.to_csv(a.bands_table, sep="\t", index=False)

# ------------------------------------------------------------------- patterns, central setting
D = S[(S.branches_say == "branches differ") & (S.branches_low == 0)]
pat = D.groupby(["group", "pattern"]).agg(sites=("pos", "size"), substitutions=("kind", lambda x: int((x == "substitution").sum())),
                                          branches_with_alternative=("branches_A", "first"),
                                          median_not_reference_pct=("not_reference_pct", "median")).reset_index()
pat = pat.sort_values(["group", "sites"], ascending=[True, False])
pat.insert(1, "branches", " ".join(samples))
pat.to_csv(a.patterns, sep="\t", index=False)

# --------------------------------------------------------- runs of one base, central setting
# how many runs of each length the chromosomes have, outside the masked and excluded stretches
RUN_CAP = 30
in_reference = np.zeros(RUN_CAP + 1, dtype=np.int64)
letters_acgt = np.frombuffer(b"ACGT", dtype=np.uint8)
for seq, sequence in reference.items():
    if sequence_group(seq) != "chromosomes":
        continue
    arr = np.frombuffer(sequence, dtype=np.uint8)
    starts = np.concatenate([[0], np.flatnonzero(arr[1:] != arr[:-1]) + 1])
    run_len = np.diff(np.concatenate([starts, [len(arr)]]))
    keep = np.isin(arr[starts], letters_acgt) & (run_len >= a.min_run)
    v = stretches.get(seq, [])
    if v:
        b = np.array([x[0] for x in v])
        e = np.array([x[1] for x in v])
        i = np.searchsorted(b, starts, side="right") - 1
        keep &= ~((i >= 0) & (e[np.maximum(i, 0)] > starts))
    in_reference += np.bincount(np.minimum(run_len[keep], RUN_CAP), minlength=RUN_CAP + 1)
    del arr, starts, run_len, keep

R = S[(S.kind == "run of one base") & (S.group == "chromosomes")]
run_rows = []
for n, x in R.groupby(np.minimum(R.copies_in_reference, RUN_CAP)):
    c = x.class_one_alternative.to_numpy()
    c2 = x.class_not_reference.to_numpy()
    run_rows.append(dict(run_length=int(n), runs_in_reference=int(in_reference[int(n)]), sites=len(x),
                         insertions=int((x.type == "insertion").sum()),
                         deletions=int((x.type == "deletion").sum()),
                         one_alternative_under_50=int((c < 50).sum()), one_alternative_50_to_90=int(((c >= 50) & (c < 90)).sum()),
                         one_alternative_90_to_95=int(((c >= 90) & (c < 95)).sum()), one_alternative_95_to_99=int(((c >= 95) & (c < 99)).sum()),
                         one_alternative_99_or_more=int((c >= 99).sum()),
                         not_reference_90_or_more=int((c2 >= 90).sum()), not_reference_99_or_more=int((c2 >= 99).sum()),
                         reads_longer_50_or_more=int(((c >= 50) & (x.type == "insertion")).sum()),
                         reads_shorter_50_or_more=int(((c >= 50) & (x.type == "deletion")).sum()),
                         one_base_50_or_more=int(((c >= 50) & (x.length.abs() == 1)).sum())))
    # the sites of normal depth at which most reads show a run one base longer: how far the reads agree
    one = x[(c >= 50) & (x.type == "insertion").to_numpy() & (x.length.abs() == 1).to_numpy() & (x.depth_class == "normal").to_numpy()]
    alt_pct, ref_pct = 100 * one.alt_reads / one.reads, 100 * one.ref_reads / one.reads
    run_rows[-1].update(one_longer_normal_depth=len(one),
                        one_longer_alternative_pct_median=round(float(alt_pct.median()), 1) if len(one) else "",
                        one_longer_alternative_pct_p10=round(float(alt_pct.quantile(0.1)), 1) if len(one) else "",
                        one_longer_alternative_pct_p90=round(float(alt_pct.quantile(0.9)), 1) if len(one) else "",
                        one_longer_reference_pct_median=round(float(ref_pct.median()), 1) if len(one) else "")
RT = pd.DataFrame(run_rows)
RT.to_csv(a.runs, sep="\t", index=False)

# ------------------------------------------------- both shares at once, central setting, chromosomes
two_edges = [0] + edges
two_labels = [f"under {edges[0]:g}"] + band_labels


def two_band(pct):
    return two_labels[int(np.searchsorted(two_edges, pct, side="right")) - 1]


C2 = S[S.group == "chromosomes"]
TS = (pd.DataFrame(dict(kind=C2.kind.to_numpy(), not_reference_band_pct=[two_band(x) for x in C2.class_not_reference],
                        one_alternative_band_pct=[two_band(x) for x in C2.class_one_alternative]))
      .groupby(["kind", "not_reference_band_pct", "one_alternative_band_pct"]).size().rename("sites").reset_index())
TS["kind"] = pd.Categorical(TS.kind, KINDS)
for col in ("not_reference_band_pct", "one_alternative_band_pct"):
    TS[col] = pd.Categorical(TS[col], two_labels)
TS = TS.sort_values(["kind", "not_reference_band_pct", "one_alternative_band_pct"])
TS.to_csv(a.two_shares, sep="\t", index=False)

# ------------------------------------------------------------------------------------- summary
L = []
w = L.append
chrom = S[S.group == "chromosomes"]
mbp = lengths["chromosomes"] / 1e6
gc_ = central_depth[central_depth.group == "chromosomes"]
rel_ = gc_.depth / single
cs = pd.Series(dict(positions_not_n=lengths["chromosomes"], positions_with_reads=int(gc_.positions.sum()),
                    positions_depth_normal=int(gc_.positions[(rel_ >= a.depth_low) & (rel_ <= a.depth_high)].sum()),
                    positions_depth_low=int(gc_.positions[rel_ < a.depth_low].sum()) + lengths["chromosomes"] - int(gc_.positions.sum()),
                    positions_depth_high=int(gc_.positions[rel_ > a.depth_high].sum())))
w("Where the reads disagree with the reference, position by position")
w("=" * 66)
w("")
w(f"Central setting: {central}. Samples (branches): {len(samples)}. Single-copy depth (median reads per position of the")
w(f"chromosomes, central setting): {single:g}. A branch judges a site with {a.branch_min_reads} reads or more, and agrees or keeps")
w(f"the reference at a share of {a.branch_share:g} or more. Shares are in whole percent, rounded down.")
w("")
w("1. Positions of the chromosomes by depth, central setting")
w(f"   positions that are not N                       {int(cs.positions_not_n):>13,}")
w(f"   with at least one read                         {int(cs.positions_with_reads):>13,}  ({100 * cs.positions_with_reads / cs.positions_not_n:.2f}%)")
w(f"   depth {a.depth_low:g} to {a.depth_high:g} of single-copy (normal)        {int(cs.positions_depth_normal):>13,}  ({100 * cs.positions_depth_normal / cs.positions_not_n:.2f}%)")
w(f"   lower                                          {int(cs.positions_depth_low):>13,}  ({100 * cs.positions_depth_low / cs.positions_not_n:.2f}%)")
w(f"   higher                                         {int(cs.positions_depth_high):>13,}  ({100 * cs.positions_depth_high / cs.positions_not_n:.2f}%)")
w("")
w("2. Sites listed under the central setting, by group")
w("   group                sites   substitutions   run of one base   short repeat   other indel")
for grp, x in S.groupby("group"):
    v = [int((x.kind == k).sum()) for k in KINDS]
    w(f"   {grp:<14} {len(x):>11,}   {v[0]:>13,}   {v[1]:>15,}   {v[2]:>12,}   {v[3]:>11,}")
w("")
w("3. Sites of the chromosomes (outside masked and excluded stretches) at or above each cutoff, central setting")
for m, label in (("one_alternative", "share = reads that show one alternative"), ("not_reference", "share = reads that do not show the reference")):
    w(f"   {label}")
    w("   share at least    substitutions   run of one base   short repeat   other indel       all   per Mbp")
    for x in (50, 60, 70, 80, 90, 95, 99, 100):
        v = [int(CT.sites[(CT.group == "chromosomes") & (CT.kind == k) & (CT.measure == m) & (CT.branch_condition == "none")
                          & (CT.share_at_least_pct == x)].sum()) for k in KINDS]
        w(f"   {x:>5}%            {v[0]:>13,}   {v[1]:>15,}   {v[2]:>12,}   {v[3]:>11,}   {sum(v):>7,}   {sum(v) / mbp:7.1f}")
w("")
w(f"4. The same with the branches asked: every one of the {len(samples)} branches has {a.branch_min_reads} reads or more and a share of the")
w(f"   alternative of {a.branch_share:g} or more (share of the pool = reads that show one alternative)")
w("   share at least    substitutions   run of one base   short repeat   other indel       all")
for x in (50, 60, 70, 80, 90, 95, 99, 100):
    v = [int(CT.sites[(CT.group == "chromosomes") & (CT.kind == k) & (CT.measure == "one_alternative") & (CT.branch_condition == "every branch")
                      & (CT.branch_min_reads == a.branch_min_reads) & (np.isclose(CT.branch_min_share, a.branch_share))
                      & (CT.share_at_least_pct == x)].sum()) for k in KINDS]
    w(f"   {x:>5}%            {v[0]:>13,}   {v[1]:>15,}   {v[2]:>12,}   {v[3]:>11,}   {sum(v):>7,}")
w(f"   A softer question: no branch with {a.branch_min_reads} reads or more keeps the reference (a share of the reference of {a.branch_share:g} or more);")
w("   and the depth of the site is normal. Sites of all kinds at or above each cutoff:")
w("   share at least    measure            no condition   no branch keeps the reference   depth normal   both")
for m in MEASURES:
    for x in (50, 60, 70, 80, 90, 95, 99, 100):
        v = [int(CT.sites[(CT.group == "chromosomes") & (CT.measure == m) & (CT.branch_condition == cond) & (CT.share_at_least_pct == x)].sum())
             for cond in ("none", "no branch keeps the reference", "depth normal", "no branch keeps the reference, depth normal")]
        w(f"   {x:>5}%            {m:<16} {v[0]:>13,}   {v[1]:>29,}   {v[2]:>12,}   {v[3]:>6,}")
w("   Other ways of asking the branches, for the sites with a share of 90% or more (one alternative, all kinds):")
w("   every branch has at least k reads and a share of the alternative of at least y")
w("   k \\ y    " + "   ".join(f"{y:>7g}" for y in a.branch_shares_tried))
for k in K_TRIED:
    v = [int(CT.sites[(CT.group == "chromosomes") & (CT.measure == "one_alternative") & (CT.branch_condition == "every branch")
                      & (CT.branch_min_reads == k) & (np.isclose(CT.branch_min_share, y)) & (CT.share_at_least_pct == 90)].sum())
         for y in a.branch_shares_tried]
    w(f"   {k:>3}      " + "   ".join(f"{x:>7,}" for x in v))
w("")
w("5. What the sites in each band of share are (chromosomes, share = reads that show one alternative)")
b1 = BT[(BT.measure == "one_alternative") & (BT.group == "chromosomes")]
says = ["every branch agrees", "branches differ", "some branch mixed", "every branch keeps the reference", "no branch judges"]
w("   band (%)              sites   every branch agrees   branches differ   some branch mixed   keeps reference   no branch judges   depth normal")
for band in band_labels:
    x = b1[b1.band_pct == band]
    n = int(x.sites.sum())
    if n == 0:
        continue
    v = [int(x.sites[x.branches_say == s].sum()) for s in says]
    w(f"   {band:<18} {n:>8,}   {v[0]:>8,} ({100 * v[0] / n:4.1f}%)   {v[1]:>7,} ({100 * v[1] / n:4.1f}%)   {v[2]:>8,} ({100 * v[2] / n:4.1f}%)"
      f"   {v[3]:>7,} ({100 * v[3] / n:4.1f}%)   {v[4]:>8,} ({100 * v[4] / n:4.1f}%)   {100 * x.sites[x.depth_class == 'normal'].sum() / n:6.1f}%")
w("   by kind")
w("   band (%)              substitutions   run of one base   short repeat   other indel")
for band in band_labels:
    x = b1[b1.band_pct == band]
    if int(x.sites.sum()) == 0:
        continue
    v = [int(x.sites[x.kind == k].sum()) for k in KINDS]
    w(f"   {band:<18}    {v[0]:>13,}   {v[1]:>15,}   {v[2]:>12,}   {v[3]:>11,}")
w("   substitutions only, by what the branches say")
w("   band (%)              sites   every branch agrees   branches differ   some branch mixed   keeps reference   no branch judges")
for band in band_labels:
    x = b1[(b1.band_pct == band) & (b1.kind == "substitution")]
    n = int(x.sites.sum())
    if n == 0:
        continue
    v = [int(x.sites[x.branches_say == s_].sum()) for s_ in says]
    w(f"   {band:<18} {n:>8,}   {v[0]:>19,}   {v[1]:>15,}   {v[2]:>17,}   {v[3]:>15,}   {v[4]:>16,}")
w("   by distance to the next site of the same band or a higher one")
near_labels = [f"within {n}" for n in sorted(a.near_bp)] + [f"over {max(a.near_bp)}"]
w("   band (%)              " + "   ".join(f"{x:>12}" for x in near_labels))
for band in band_labels:
    x = b1[b1.band_pct == band]
    if int(x.sites.sum()) == 0:
        continue
    w(f"   {band:<18}    " + "   ".join(f"{int(x.sites[x.next_site == n].sum()):>12,}" for n in near_labels))
w("")
w("6. Sites where the branches differ: every branch judges, each is A (agrees) or R (keeps the reference), both occur")
dc = D[D.group == "chromosomes"]
w(f"   chromosomes: {len(dc):,} sites, {int((dc.kind == 'substitution').sum()):,} of them substitutions")
w("   branches with the alternative    sites   substitutions")
for n, x in dc.groupby("branches_A"):
    w(f"   {int(n):>6}                        {len(x):>8,}   {int((x.kind == 'substitution').sum()):>8,}")
w(f"   the {a.top_patterns} most common patterns (branches in the order {' '.join(samples)})")
for _, r in pat[pat.group == "chromosomes"].head(a.top_patterns).iterrows():
    w(f"   {r.pattern}   {int(r.sites):>7,} sites   {int(r.substitutions):>7,} substitutions   median share {r.median_not_reference_pct:5.1f}%")
w("")
w("7. Length changes in runs of one base, by length of the run in the reference (chromosomes; share = one alternative)")
w("   run   runs in the reference     sites   under 50%   50 to 90%   90 to 95%   95 to 99%   99% or more   not reference 90% or more   50% or more, of the runs")
for _, r in RT.iterrows():
    over = int(r.sites - r.one_alternative_under_50)
    w(f"   {int(r.run_length):>3}{'+' if r.run_length == RUN_CAP else ' '}   {int(r.runs_in_reference):>17,}  {int(r.sites):>8,}   {int(r.one_alternative_under_50):>9,}   {int(r.one_alternative_50_to_90):>9,}   "
      f"{int(r.one_alternative_90_to_95):>9,}   {int(r.one_alternative_95_to_99):>9,}   {int(r.one_alternative_99_or_more):>11,}   {int(r.not_reference_90_or_more):>11,}"
      f"               {100 * over / max(1, r.runs_in_reference):8.3f}%")
w("   the sites with a share of 50% or more: do the reads show a longer run or a shorter one, and by how much")
w("   run       sites   reads show a longer run   a shorter run   the change is one base")
for _, r in RT.iterrows():
    over = int(r.sites - r.one_alternative_under_50)
    if over == 0:
        continue
    w(f"   {int(r.run_length):>3}{'+' if r.run_length == RUN_CAP else ' '}  {over:>9,}   {int(r.reads_longer_50_or_more):>9,} ({100 * r.reads_longer_50_or_more / over:5.1f}%)   "
      f"{int(r.reads_shorter_50_or_more):>13,}   {int(r.one_base_50_or_more):>9,} ({100 * r.one_base_50_or_more / over:5.1f}%)")
tot = RT[["sites", "one_alternative_under_50", "reads_longer_50_or_more", "reads_shorter_50_or_more", "one_base_50_or_more"]].sum()
over = int(tot.sites - tot.one_alternative_under_50)
w(f"   all   {over:>9,}   {int(tot.reads_longer_50_or_more):>9,} ({100 * tot.reads_longer_50_or_more / max(1, over):5.1f}%)   "
  f"{int(tot.reads_shorter_50_or_more):>13,}   {int(tot.one_base_50_or_more):>9,} ({100 * tot.one_base_50_or_more / max(1, over):5.1f}%)")
w("   the sites of normal depth at which 50% or more of the reads show a run one base longer than the reference:")
w("   how far the reads agree, by length of the run. The reads that show the reference length there are mostly reads")
w("   that came out one base short, which happens more often the longer the run")
w("   run       sites   share of reads that show the longer run: median   10% of sites below   90% of sites below   reads that show the reference length: median")
for _, r in RT.iterrows():
    if r.one_longer_normal_depth < 20:
        continue
    w(f"   {int(r.run_length):>3}{'+' if r.run_length == RUN_CAP else ' '}  {int(r.one_longer_normal_depth):>9,}   {float(r.one_longer_alternative_pct_median):>47.1f}%   {float(r.one_longer_alternative_pct_p10):>18.1f}%   "
      f"{float(r.one_longer_alternative_pct_p90):>18.1f}%   {float(r.one_longer_reference_pct_median):>43.1f}%")
w("")
w("8. The two shares at once (chromosomes): rows are the share of reads that do not show the reference,")
w("   columns the share of reads that show one alternative. A site far below the diagonal is one where the")
w("   reads agree that the reference is wrong but not on what is right.")
for kind in KINDS:
    x = TS[TS.kind == kind]
    w(f"   {kind}")
    w("   not reference \\ one alternative   " + "   ".join(f"{c_:>15}" for c_ in two_labels) + "             all")
    for rb in two_labels:
        v = [int(x.sites[(x.not_reference_band_pct == rb) & (x.one_alternative_band_pct == cb)].sum()) for cb in two_labels]
        if sum(v):
            w(f"   {rb:<32}   " + "   ".join(f"{n:>15,}" for n in v) + f"   {sum(v):>13,}")
w("")
w("9. Every setting: positions of the chromosomes with normal depth, and sites of the chromosomes by share,")
w(f"   on the sample of chunks on which every setting was run ({sample_lengths['chromosomes'] / 1e6:,.1f} Mbp of the chromosomes that are not N,")
w(f"   {100 * sample_lengths['chromosomes'] / lengths['chromosomes']:.1f}% of them; share = reads that show one alternative; s substitutions, i indels)")
w("   setting                 varied            normal depth    s under 10    s 10 to 90   s 90 or more    i under 10    i 10 to 90   i 90 or more   90 or more, not in central   central only")
for _, r in ST.iterrows():
    w(f"   {r.setting:<23} {r.varied:<16} {100 * r.positions_depth_normal / r.positions_not_n:10.2f}%   {int(r.substitutions_one_alternative_under_10):>11,}   "
      f"{int(r.substitutions_one_alternative_10_to_50 + r.substitutions_one_alternative_50_to_90):>11,}   {int(r.substitutions_one_alternative_90_or_more):>12,}   "
      f"{int(r.indels_one_alternative_under_10):>11,}   {int(r.indels_one_alternative_10_to_50 + r.indels_one_alternative_50_to_90):>11,}   "
      f"{int(r.indels_one_alternative_90_or_more):>12,}   {int(r.sites_90_one_alternative_not_central):>12,}   {int(r.sites_90_one_alternative_central_only):>24,}")
w("")
w(f"   The same settings against the clean differences among branches: the {int(ST.clean_differences.iloc[0]):,} substitutions of the sample of chunks at which,")
w("   under the central setting, every branch judges and each agrees or keeps the reference. `listed`: still listed with the")
w("   same alternative. `reads with the alternative`: at those sites, as a share of what the central setting counts there.")
w("   `other low-share substitutions`: the substitutions under 10% that are not among them.")
w("   setting                 varied            listed            reads with the alternative   all reads at those sites   other low-share substitutions")
cen_row = ST[ST.setting == central].iloc[0]
for _, r in ST.iterrows():
    w(f"   {r.setting:<23} {r.varied:<16} {int(r.clean_differences_listed):>6,} ({100 * r.clean_differences_listed / max(1, r.clean_differences):5.1f}%)   "
      f"{100 * r.clean_differences_alt_reads / max(1, cen_row.clean_differences_alt_reads):>24.1f}%   {100 * r.clean_differences_reads / max(1, cen_row.clean_differences_reads):>22.1f}%   "
      f"{int(r.substitutions_one_alternative_under_10 - r.clean_differences_listed_under_10):>29,}")
with open(a.summary, "w") as out:
    out.write("\n".join(L) + "\n")
