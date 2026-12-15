#!/usr/bin/env python3
"""The changes of the correction: tables, summary and figures. Run by stage_01_genome/Snakefile
(rule cor_report).

It decides nothing. The rule is in the config (`correction`), scripts/correction_sites.py
applies it, and bcftools consensus makes the changes. Everything here is inferred from short
reads: a `change` is a site at which the reads pass the rule, and the corrected reference is the
sequence that most reads of the sampled branches show, not a sequence known to be right.

Words (as in scripts/correction_sites.py)
  site, reads, the alternative, not_reference, one_alternative, kind, depth of a site, usual
  depth, relative depth, group: see there
  change       a site that passes the rule and does not touch the same bases as another change:
               one record of the VCF file of changes
  branches     per branch, at a site: A agrees with the alternative, R keeps the reference,
               M mixed, - too few reads (config: disagreements.branch_min_reads, branch_share)

Tables
  --funnel-table     per part (haplotypes, organelles) and kind: sites listed, sites left after
                     each test of the rule in turn, taken out because they touch another change,
                     and changed
  --kinds-table      changes by group, kind and type, with the bases inserted and deleted
  --sequences-table  per sequence of the reference: length before and after, and its changes
                     (classes of more than 50 sequences, the decoys, are one row)
  --runs-table       changes in runs of one base: by the length of the run in the old reference
                     and by how the length changes
  --branches-table   per kind: changes by what the branches show. The rule does not ask what
                     the branches show; this table says what that leaves in
  --keep-table       the changes at which a branch keeps the reference: per kind, by which
                     branches keep it
  --near-table       the changes that lie within the largest distance of --near of a site of the
                     table of sites that was not changed (so: a site at which at least the
                     lowest share of that table does not show the reference). The pileup can
                     write one difference as two sites; if one passes and the other does not,
                     the new sequence is one that no read shows. One row per change, with the
                     nearest such site and why it was not changed
  --depth-table      the sites that pass the two shares and are of a kind that is changed, by
                     their relative depth in classes of 0.1 (the limits on depth then decide):
                     per kind, and how many are in a stretch that is not used. Fewer reads are
                     counted beside a run that is too short in the reference than elsewhere, so
                     these sites lie below the usual depth, and the lower limit cuts into them
  --depth-kmers-table  the same sites in classes of depth split at the limits of the rule and at
                     --depth-limits (lower limits that were tried), per kind and class of run
                     length: how many were changed, how many Merfin was asked about
                     (--merfin-asked: the sites of the k-mer part, listed under the central
                     setting of the measurement), and at how many Merfin keeps the alternative
                     (--merfin-kept). It is the evidence for the lower limit on depth
  --settings-table   the correction counts reads at any mapping quality; the central setting of
                     the measurement asked for a minimum. Both ways: what the changes are under
                     the central setting, and what becomes of the sites that pass the two shares
                     there
  --windows-table    changes per window along the chromosomes (positions of the old reference)
  --summary          the numbers of the report, as text
Figures
  --chromosomes-figure   every chromosome: changes in runs of one base per window as bars, each
                         substitution and each other insertion or deletion as a mark
  --figure               run lengths of the changed runs; relative depth of the sites that pass
                         the two shares, with the limits; changes per Mbp of each chromosome
"""
import argparse
import gzip
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ap = argparse.ArgumentParser()
ap.add_argument("--vcf", required=True)
ap.add_argument("--sites", required=True)
ap.add_argument("--funnel", required=True)
ap.add_argument("--units", required=True)
ap.add_argument("--overlaps", required=True)
ap.add_argument("--central-sites", required=True)
ap.add_argument("--old-fai", required=True)
ap.add_argument("--new-fai", required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--stretches", required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--old-name", required=True)
ap.add_argument("--new-name", required=True)
ap.add_argument("--setting", required=True)
ap.add_argument("--central-setting", required=True)
ap.add_argument("--min-not-reference", type=float, required=True)
ap.add_argument("--min-one-alternative", type=float, required=True)
ap.add_argument("--depth-low", type=float, required=True)
ap.add_argument("--depth-high", type=float, required=True)
ap.add_argument("--kinds", required=True)
ap.add_argument("--window", type=int, required=True)
ap.add_argument("--run-lengths", type=int, nargs="+", required=True, help="runs of one base are also summed in classes split at these lengths")
ap.add_argument("--keep-table", required=True)
ap.add_argument("--near", type=int, nargs="+", required=True, help="distances (bases) at which a change counts as beside a site that was not changed")
ap.add_argument("--near-table", required=True)
ap.add_argument("--depth-table", required=True)
ap.add_argument("--depth-limits", type=float, nargs="+", required=True, help="lower limits on depth that were tried: classes are split there")
ap.add_argument("--merfin-asked", required=True, help="VCF file of the sites that Merfin was asked about")
ap.add_argument("--merfin-kept", required=True, help="VCF file of the sites at which Merfin keeps the alternative")
ap.add_argument("--depth-kmers-table", required=True)
ap.add_argument("--funnel-table", required=True)
ap.add_argument("--kinds-table", required=True)
ap.add_argument("--sequences-table", required=True)
ap.add_argument("--runs-table", required=True)
ap.add_argument("--branches-table", required=True)
ap.add_argument("--settings-table", required=True)
ap.add_argument("--windows-table", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--chromosomes-figure", required=True)
ap.add_argument("--figure", required=True)
a = ap.parse_args()
W = a.window
KINDS = [k.strip() for k in a.kinds.split(",")]
ALL_KINDS = ["substitution", "run of one base", "short repeat", "other indel"]

seq_class = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.sequence_classes) if line.strip())
old_fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.old_fai))}
new_fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.new_fai))}
chroms = [s for s in old_fai if seq_class.get(s, "").partition(":")[0] in a.haplotypes and seq_class[s].endswith(":chromosome")]
chroms.sort(key=lambda s: (a.haplotypes.index(seq_class[s].partition(":")[0]), s))


def pct(n, d):
    """n of d as a percentage, in words"""
    return f"{100 * n / d:.1f}%" if d else "none"


def read_bed(path):
    d = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and not line.startswith("#"):
            d[f[0]].append((int(f[1]), int(f[2])))
    return d


n_runs, stretches = read_bed(a.n_bed), read_bed(a.stretches)
n_bp = {s: sum(e - b for b, e in v) for s, v in n_runs.items()}


def part_of(seq):
    return "haplotypes" if ":" in seq_class.get(seq, "") else "organelles"


# ------------------------------------------------------------------------------------ the changes
rows = []
with gzip.open(a.vcf, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        i = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        rows.append(dict(seq=f[0], pos=int(f[1]), ref=f[3], alt=f[4], kind=i["KIND"].replace("_", " "), type=i["TYPE"],
                         length=int(i["LEN"]), unit=i.get("UNIT", ""), copies=int(i.get("COPIES", 0)), reads=int(i["READS"]),
                         not_reference=float(i["NOTREF"]), one_alternative=float(i["ONEALT"]), depth=int(i["DEPTH"]),
                         relative_depth=float(i["RELDEPTH"]), group=i["GROUP"], branches=i["BRANCHES"], keep=int(i["KEEPREF"])))
C = pd.DataFrame(rows)
C["part"] = [part_of(s) for s in C.seq]
C["signed"] = np.where(C.type == "insertion", C.length, np.where(C.type == "deletion", -C.length, 0))
GROUPS = list(dict.fromkeys(["chromosomes", "stretches", "unplaced"] + sorted(set(C.group))))

# -------------------------------------------------------------------------------------- the funnel
O = pd.read_csv(a.overlaps, sep="\t", keep_default_na=False)
O["kind"] = [dict(x.split("=", 1) for x in info.split(";") if "=" in x)["KIND"].replace("_", " ") for info in O["info"]]
O["part"] = [part_of(s) for s in O.seq]
F = pd.read_csv(a.funnel, sep="\t")
F["taken_out_touching_another_change"] = [int(((O.part == r.part) & (O.kind == r.kind)).sum()) for r in F.itertuples()]
F["changed"] = [int(((C.part == r.part) & (C.kind == r.kind)).sum()) for r in F.itertuples()]
last = [c for c in F.columns if c.startswith("left_after_")][-1]
if not (F[last] - F.taken_out_touching_another_change == F.changed).all():
    raise SystemExit("the sites that pass, less those taken out, are not the changes of the VCF file")
F.to_csv(a.funnel_table, sep="\t", index=False)

# ------------------------------------------------------------------------- by group, kind and type
KT = (C.groupby(["group", "kind", "type"]).agg(changes=("pos", "size"), bases_inserted=("signed", lambda x: int(x[x > 0].sum())),
                                               bases_deleted=("signed", lambda x: int(-x[x < 0].sum()))).reset_index())
KT["g"] = [GROUPS.index(g) for g in KT.group]
KT["k"] = [ALL_KINDS.index(k) for k in KT.kind]
KT = KT.sort_values(["g", "k", "type"]).drop(columns=["g", "k"])
KT.to_csv(a.kinds_table, sep="\t", index=False)

# ------------------------------------------------------------------------------------ by sequence
per_class = Counter(seq_class.get(s, "") for s in old_fai)
pooled = {c for c, n in per_class.items() if n > 50}
by_seq = {s: x for s, x in C.groupby("seq")}
seq_rows, pool = [], defaultdict(lambda: [0, 0, 0])
for s, length in old_fai.items():
    cls = seq_class.get(s, "")
    if cls in pooled:
        if s in by_seq or new_fai[s] != length:
            raise SystemExit(f"{s}: a sequence of a class that is not corrected has changed")
        pool[cls][0] += 1
        pool[cls][1] += length
        pool[cls][2] += new_fai[s]
        continue
    x = by_seq.get(s)
    ins = int(x.signed[x.signed > 0].sum()) if x is not None else 0
    dele = int(-x.signed[x.signed < 0].sum()) if x is not None else 0
    if new_fai[s] != length + ins - dele:
        raise SystemExit(f"{s}: the new length is not the old length with its changes")
    usable = length - n_bp.get(s, 0)
    n = 0 if x is None else len(x)
    seq_rows.append(dict(sequence=s, sequence_class=cls, length_before=length, length_after=new_fai[s], changes=n,
                         substitutions=0 if x is None else int((x.kind == "substitution").sum()),
                         insertions=0 if x is None else int((x.type == "insertion").sum()),
                         deletions=0 if x is None else int((x.type == "deletion").sum()),
                         bases_inserted=ins, bases_deleted=dele, length_change=ins - dele,
                         bases_not_n=usable, changes_per_mbp_not_n=round(1e6 * n / usable, 2) if usable else 0))
for cls, (n, before, after) in pool.items():
    seq_rows.append(dict(sequence=f"{cls} ({n} sequences)", sequence_class=cls, length_before=before, length_after=after, changes=0,
                         substitutions=0, insertions=0, deletions=0, bases_inserted=0, bases_deleted=0, length_change=0,
                         bases_not_n="", changes_per_mbp_not_n=""))
ST = pd.DataFrame(seq_rows)
ST.to_csv(a.sequences_table, sep="\t", index=False)

# ------------------------------------------------------------------------------- runs of one base
R = C[C.kind == "run of one base"]
how = np.where(R.signed == 1, "one_base_longer", np.where(R.signed == 2, "two_bases_longer", np.where(
    R.signed > 2, "three_or_more_longer", np.where(R.signed == -1, "one_base_shorter", "two_or_more_shorter"))))
HOW = ["one_base_longer", "two_bases_longer", "three_or_more_longer", "one_base_shorter", "two_or_more_shorter"]
RT = pd.crosstab(R.copies, how).reindex(columns=HOW, fill_value=0)
RT.insert(0, "changes", RT.sum(axis=1))
RT.index.name = "run_length_in_old_reference"
RT.reset_index().to_csv(a.runs_table, sep="\t", index=False)


# ------------------------------------------------------------------------------------ the branches
def branch_class(pattern, keep):
    if keep:
        return "one_branch_keeps_reference" if keep == 1 else "two_branches_keep_reference" if keep == 2 else "three_or_more_keep_reference"
    if "M" in pattern:
        return "none_keeps_reference_some_mixed"
    return "all_agree_some_with_too_few_reads" if "-" in pattern else "all_branches_agree"


BC = ["all_branches_agree", "all_agree_some_with_too_few_reads", "none_keeps_reference_some_mixed", "one_branch_keeps_reference",
      "two_branches_keep_reference", "three_or_more_keep_reference"]
C["branch_class"] = [branch_class(p, k) for p, k in zip(C.branches, C.keep)]
BT = pd.crosstab([C.part, C.kind], C.branch_class).reindex(columns=BC, fill_value=0)
BT.insert(0, "changes", BT.sum(axis=1))
BT = BT.reset_index()
BT["k"] = [ALL_KINDS.index(k) for k in BT.kind]
BT = BT.sort_values(["part", "k"]).drop(columns="k")
BT.to_csv(a.branches_table, sep="\t", index=False)
branch_names = []
with gzip.open(a.vcf, "rt") as fh:
    for line in fh:
        if line.startswith("##branches="):
            branch_names = line.rstrip("\n").split("=", 1)[1].split(",")
        if not line.startswith("##"):
            break
C["keepers"] = [" ".join(n for n, letter in zip(branch_names, p) if letter == "R") for p in C.branches]
KP = C[C.keep > 0].groupby(["kind", "keepers"]).size().reset_index(name="changes")
KP["k"] = [ALL_KINDS.index(k) for k in KP.kind]
KP = KP.sort_values(["k", "changes", "keepers"], ascending=[True, False, True]).drop(columns="k")
KP.rename(columns={"keepers": "branches_that_keep_the_reference"}).to_csv(a.keep_table, sep="\t", index=False)

# --------------------------------------------------------------- the correction and the central setting
S = pd.read_csv(a.sites, sep="\t", keep_default_na=False,
                usecols=["part", "seq", "pos", "group", "kind", "type", "length", "unit", "copies_in_reference", "alt", "not_reference_pct",
                         "relative_depth", "outcome"])
S["allele"] = np.where(S.type == "substitution", S.alt, S.unit)
taken = set(zip(O.seq, O.pos, np.where(O.ref.str.len() == O.alt.str.len(), "substitution",
                                       np.where(O.ref.str.len() < O.alt.str.len(), "insertion", "deletion"))))
S["status"] = np.where(S.outcome != "passes", S.outcome,
                       np.where([k in taken for k in zip(S.seq, S.pos, S.type)], "touches another change", "changed"))
if int((S.status == "changed").sum()) != len(C):
    raise SystemExit("the table of sites and the VCF file do not have the same changes")
key = ["seq", "pos", "type", "length", "allele"]
Z = pd.read_csv(a.central_sites, sep="\t", keep_default_na=False,
                usecols=["seq", "pos", "group", "kind", "type", "length", "unit", "alt", "not_reference_pct", "one_alternative_pct"])
Z["allele"] = np.where(Z.type == "substitution", Z.alt, Z.unit)
Z["both_shares"] = (Z.not_reference_pct >= a.min_not_reference) & (Z.one_alternative_pct >= a.min_one_alternative)
hap = S[S.part == "haplotypes"]
m = hap[hap.status == "changed"].merge(Z[key + ["both_shares"]], on=key, how="left")
m["what"] = np.where(m.both_shares.isna(), "not listed under the central setting",
                     np.where(m.both_shares == True, "passes both shares under the central setting too",   # noqa: E712
                              "listed under the central setting, a share does not pass"))
set_rows = [dict(comparison="the changes in the haplotypes, under the central setting", kind=k, what=w, sites=int(n))
            for (k, w), n in m.groupby(["kind", "what"]).size().items()]
z = Z[Z.both_shares & Z.kind.isin(KINDS) & Z.group.isin(["chromosomes", "stretches", "unplaced"])]
m = z.merge(hap[key + ["status"]], on=key, how="left")
m["what"] = np.where(m.status.isna(), f"not in the table of the correction (not_reference under its lowest share there)", m.status)
set_rows += [dict(comparison="the sites that pass both shares under the central setting, in the correction", kind=k, what=w, sites=int(n))
             for (k, w), n in m.groupby(["kind", "what"]).size().items()]
SET = pd.DataFrame(set_rows)
SET = pd.concat([SET, SET.groupby(["comparison", "what"], as_index=False).sites.sum().assign(kind="all kinds")], ignore_index=True)
ALL_KINDS.append("all kinds")
SET["k"] = [ALL_KINDS.index(k) for k in SET.kind]
SET = SET.sort_values(["comparison", "k", "sites"], ascending=[True, True, False]).drop(columns="k")
SET = SET[["comparison", "kind", "what", "sites"]]
SET.to_csv(a.settings_table, sep="\t", index=False)
ALL_KINDS.remove("all kinds")

# ------------------------------------------------------- changes beside a site that was not changed
far = max(a.near)
S_changed, S_left = S[S.status == "changed"], S[S.status != "changed"]
near_rows = []
for seq, c in S_changed.groupby("seq", sort=False):
    o = S_left[S_left.seq == seq].sort_values("pos")
    if not len(o):
        continue
    op, cp = o.pos.to_numpy(), c.pos.to_numpy()
    at = np.clip(np.searchsorted(op, cp), 1, len(op) - 1) if len(op) > 1 else np.zeros(len(cp), dtype=int)
    left = np.maximum(at - 1, 0)
    nearest = np.where(np.abs(op[left] - cp) <= np.abs(op[at] - cp), left, at)
    dist = np.abs(op[nearest] - cp)
    for i in np.nonzero(dist <= far)[0]:
        r, n = c.iloc[i], o.iloc[nearest[i]]
        near_rows.append(dict(seq=seq, pos=int(r.pos), kind=r.kind, type=r.type, length=int(r.length), distance=int(dist[i]),
                              site_not_changed_pos=int(n.pos), site_not_changed_kind=n.kind, site_not_changed_type=n.type,
                              site_not_changed_not_reference_pct=n.not_reference_pct, why_not_changed=n.status))
NEAR = pd.DataFrame(near_rows, columns=["seq", "pos", "kind", "type", "length", "distance", "site_not_changed_pos",
                                        "site_not_changed_kind", "site_not_changed_type", "site_not_changed_not_reference_pct",
                                        "why_not_changed"])
NEAR.to_csv(a.near_table, sep="\t", index=False)

# ------------------------------------------- depth of the sites that pass the two shares and the kind
DP = S[S.status.isin(["changed", "touches another change"]) | S.outcome.str.startswith("relative depth")].copy()
DP["relative_depth"] = pd.to_numeric(DP.relative_depth)
DP["length"] = pd.to_numeric(DP.length)
top = max(2.0, float(a.depth_high))
dp_edges = np.append(np.round(np.arange(0, top + 1e-9, 0.1), 1), np.inf)
DP["cls"] = np.clip(np.searchsorted(dp_edges, DP.relative_depth.to_numpy(), side="right") - 1, 0, len(dp_edges) - 2)
dp_kinds = [k for k in ALL_KINDS if (DP.kind == k).any()]
dp_rows = []
for i in range(len(dp_edges) - 1):
    x = DP[DP.cls == i]
    row = dict(relative_depth_from=f"{dp_edges[i]:g}", relative_depth_to="" if np.isinf(dp_edges[i + 1]) else f"{dp_edges[i + 1]:g}",
               sites=len(x))
    for k in dp_kinds:
        row[k.replace(" ", "_")] = int((x.kind == k).sum())
    row["in_the_haplotypes_outside_the_stretches_not_used"] = int(x.group.isin(["chromosomes", "unplaced"]).sum())
    row["in_a_stretch_not_used"] = int((x.group == "stretches").sum())
    row["in_an_organelle"] = int((x.part == "organelles").sum())
    row["changed"] = int((x.status == "changed").sum())
    dp_rows.append(row)
DEPTH = pd.DataFrame(dp_rows)
DEPTH.to_csv(a.depth_table, sep="\t", index=False)


def vcf_keys(path):
    """(sequence, position, bases added or taken away, new base of a substitution) of every record"""
    keys = set()
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as f:
        for line in f:
            if line[0] == "#":
                continue
            c = line.split("\t", 5)
            d = len(c[4]) - len(c[3])
            keys.add((c[0], int(c[1]), d, c[4].upper() if d == 0 else ""))
    return keys


asked, kept = vcf_keys(a.merfin_asked), vcf_keys(a.merfin_kept)
dp_signed = np.where(DP.type == "insertion", DP.length, np.where(DP.type == "deletion", -DP.length, 0)).astype(int)
dp_key = list(zip(DP.seq, DP.pos.astype(int), dp_signed, np.where(DP.type == "substitution", DP.alt.str.upper(), "")))
DP["asked"] = [k in asked for k in dp_key]
DP["kept"] = [k in kept for k in dp_key]
lim = sorted(set([float(x) for x in a.depth_limits] + [float(a.depth_low), float(a.depth_high)]))
rel_dp = DP.relative_depth.to_numpy()
DP["limit_class"] = np.where(rel_dp > lim[-1], len(lim), np.searchsorted(lim[:-1], rel_dp, side="right"))
LIMIT_NAMES = [f"under {lim[0]:g}"] + [f"{x:g} to {y:g}" for x, y in zip(lim[:-1], lim[1:])] + [f"over {lim[-1]:g}"]
run_edges = sorted(a.run_lengths)
run_names = ([f"under {run_edges[0]} bases"]
             + [f"{x} bases" if y == x + 1 else f"{x} to {y - 1} bases" for x, y in zip(run_edges[:-1], run_edges[1:])]
             + [f"{run_edges[-1]} bases or more"])
dp_copies = pd.to_numeric(DP.copies_in_reference, errors="coerce").fillna(0).to_numpy()
DP["kind_class"] = np.where(DP.kind == "run of one base",
                            ["run of one base, " + run_names[i] for i in np.searchsorted(run_edges, dp_copies, side="right")],
                            DP.kind)
KIND_CLASSES = [k for k in ["substitution"] + ["run of one base, " + n for n in run_names] + ["other indel"] if (DP.kind_class == k).any()]
dk_rows = []
for k in KIND_CLASSES + ["all"]:
    for i, name in enumerate(LIMIT_NAMES):
        x = DP[(DP.limit_class == i) & ((DP.kind_class == k) | (k == "all"))]
        dk_rows.append(dict(kind=k, relative_depth=name, sites_that_pass_both_shares=len(x), changed=int((x.status == "changed").sum()),
                            asked_of_merfin=int(x.asked.sum()), kept_by_merfin=int(x.kept.sum()),
                            kept_pct_of_asked=round(100 * x.kept.sum() / x.asked.sum(), 1) if x.asked.sum() else ""))
DK = pd.DataFrame(dk_rows)
DK.to_csv(a.depth_kmers_table, sep="\t", index=False)

# ------------------------------------------------------------------------- windows along the chromosomes
CLASSES = [("runs_of_one_base", C.kind == "run of one base"), ("substitutions", C.kind == "substitution"),
           ("other_indels", C.kind == "other indel")]
win_rows = []
for s in chroms:
    mask = np.zeros(old_fai[s], dtype=bool)
    for bed in (n_runs, stretches):
        for b, e in bed.get(s, ()):
            mask[b:e] = True
    n = -(-old_fai[s] // W)
    unusable = np.add.reduceat(mask, np.arange(0, old_fai[s], W)).astype(np.int64)[:n]
    here = (C.seq == s).to_numpy()
    w = ((C.pos.to_numpy()[here] - 1) // W).astype(int)
    counts = {name: np.bincount(w[sel.to_numpy()[here]], minlength=n) for name, sel in CLASSES}
    for i in range(n):
        start, end = i * W, min((i + 1) * W, old_fai[s])
        row = dict(seq=s, start=start, end=end, bases_n_or_in_a_stretch=int(unusable[i]))
        row.update({name: int(counts[name][i]) for name, _ in CLASSES})
        row["changes"] = sum(row[name] for name, _ in CLASSES)
        win_rows.append(row)
WT = pd.DataFrame(win_rows)
WT.to_csv(a.windows_table, sep="\t", index=False)

# ---------------------------------------------------------------------------------------- summary
U = pd.read_csv(a.units, sep="\t")
out = []
w = out.append
w(f"The correction of the reference: {a.old_name} to {a.new_name}")
w("=" * len(out[0]))
w("")
w("Everything here is inferred from short reads. A change is a site at which the reads pass the rule below; the corrected")
w("reference is the sequence that most reads of the sampled branches show.")
w("")
w("The rule (config: correction). A site is changed to its alternative if")
w(f"   at least {a.min_not_reference:g}% of the reads counted do not show the reference, and")
w(f"   at least {a.min_one_alternative:g}% of them show the alternative (and no other allele has as many), and")
w(f"   its kind is one of: {', '.join(KINDS)}, and")
w(f"   its depth is {a.depth_low:g} to {a.depth_high:g} times the usual depth, and")
w("   it does not touch the same bases of the reference as another site that passes.")
w(f"Reads counted: setting {a.setting} of the measurement (the central setting there is {a.central_setting}).")
w("")
w("1. The usual depth (median over the positions that are not N)")
for r in U.itertuples():
    w(f"   {r.part:<11} {r.sequences:<22} {r.positions_not_n:>14,} positions   {r.usual_depth:>9,.0f}   "
      f"(limits {a.depth_low * r.usual_depth:,.0f} to {a.depth_high * r.usual_depth:,.0f})")
w("")
w("2. Sites left after each test of the rule, in turn")
tests = [c for c in F.columns if c.startswith("left_after_")]
head = ["listed"] + [t.replace("left_after_", "").replace("_", " ") for t in tests] + ["touch another", "changed"]
w(f"   {'part':<11} {'kind':<16}" + "".join(f" {h:>16}" for h in head))
for r in F.itertuples(index=False):
    d = r._asdict()
    vals = [d["sites_listed"]] + [d[t] for t in tests] + [d["taken_out_touching_another_change"], d["changed"]]
    w(f"   {d['part']:<11} {d['kind']:<16}" + "".join(f" {v:>16,}" for v in vals))
tot = F.drop(columns=["part", "kind"]).sum()
w(f"   {'all':<11} {'':<16}" + "".join(f" {int(v):>16,}" for v in tot))
w("   (listed: sites of the pileup at which at least the lowest share of the table of sites does not show the reference)")
w("")
ins, dele = int(C.signed[C.signed > 0].sum()), int(-C.signed[C.signed < 0].sum())
old_total, new_total = sum(old_fai.values()), sum(new_fai.values())
w(f"3. The changes: {len(C):,} on {C.seq.nunique():,} sequences")
w(f"   {int((C.kind == 'substitution').sum()):,} substitutions, {int((C.type == 'insertion').sum()):,} insertions ({ins:,} bases), "
  f"{int((C.type == 'deletion').sum()):,} deletions ({dele:,} bases)")
w(f"   bases of the reference: {old_total:,} before, {new_total:,} after ({new_total - old_total:+,})")
w(f"   {'group':<12} {'kind':<16} {'type':<13} {'changes':>9} {'bases inserted':>15} {'bases deleted':>14}")
for r in KT.itertuples():
    w(f"   {r.group:<12} {r.kind:<16} {r.type:<13} {r.changes:>9,} {r.bases_inserted:>15,} {r.bases_deleted:>14,}")
w("   by kind and type")
for k in ALL_KINDS:
    x = C[C.kind == k]
    if len(x) and k != "substitution":
        i_, d_ = x[x.type == "insertion"], x[x.type == "deletion"]
        w(f"      {k:<16} {len(x):>9,}   {len(i_):>7,} insertions ({int(i_.length.sum()):,} bases)   {len(d_):>5,} deletions ({int(d_.length.sum()):,} bases)")
w("   by group")
for g, x in C.groupby("group"):
    w(f"      {g:<12} {len(x):>9,}")
w("   by kind")
for k in ALL_KINDS:
    x = C[C.kind == k]
    if len(x):
        w(f"      {k:<16} {len(x):>9,}   {100 * len(x) / len(C):5.1f}%   median share of reads that do not show the reference "
          f"{x.not_reference.median():.1f}%, that show the alternative {x.one_alternative.median():.1f}%")
w("")
w("4. Per sequence")
w(f"   {'sequence':<26} {'class':<16} {'length before':>14} {'length after':>14} {'changes':>8} {'subst.':>7} {'insertions':>10} "
  f"{'deletions':>9} {'length change':>13} {'per Mbp not N':>13}")
for r in ST.itertuples():
    w(f"   {r.sequence:<26} {r.sequence_class:<16} {r.length_before:>14,} {r.length_after:>14,} {r.changes:>8,} {r.substitutions:>7,} "
      f"{r.insertions:>10,} {r.deletions:>9,} {r.length_change:>+13,} {str(r.changes_per_mbp_not_n):>13}")
x = ST[ST.sequence.isin(chroms)]
for h in a.haplotypes:
    y = x[x.sequence_class == f"{h}:chromosome"]
    w(f"   chromosomes of {h}: {int(y.changes.sum()):,} changes, {1e6 * y.changes.sum() / y.bases_not_n.astype(int).sum():.1f} per Mbp that is not N; "
      f"per chromosome {y.changes_per_mbp_not_n.min():.1f} to {y.changes_per_mbp_not_n.max():.1f}")
w("")
w("5. Changes in runs of one base, by the length of the run in the old reference")
w(f"   {'length':>6} {'changes':>9}" + "".join(f" {h.replace('_', ' '):>20}" for h in HOW))
for n, r in RT.iterrows():
    w(f"   {n:>6} {int(r.changes):>9,}" + "".join(f" {int(r[h]):>20,}" for h in HOW))
w(f"   {'all':>6} {int(RT.changes.sum()):>9,}" + "".join(f" {int(RT[h].sum()):>20,}" for h in HOW))
edges = sorted(a.run_lengths)
w("   by class of length")
for lo, hi in zip([None] + edges, edges + [None]):
    sel = (R.copies >= (lo or 0)) & (R.copies < (hi or 10 ** 9))
    name = f"under {hi}" if lo is None else f"{lo} or more" if hi is None else f"{lo}" if hi == lo + 1 else f"{lo} to {hi - 1}"
    x = R[sel]
    w(f"      {name:>10} bases {len(x):>9,}   one base longer {int((x.signed == 1).sum()):>7,}   two bases longer {int((x.signed == 2).sum()):>7,}   "
      f"three or more longer {int((x.signed > 2).sum()):>6,}   shorter {int((x.signed < 0).sum()):>5,}")
for lo in edges:
    x = R[R.copies >= lo]
    w(f"      {lo} bases or more: {len(x):,} changes, {int((x.signed < 0).sum()):,} of them make the run shorter")
if len(R):
    w(f"   length of the changed runs: median {int(R.copies.median())}, 5% under {int(R.copies.quantile(0.05))}, "
      f"95% up to {int(R.copies.quantile(0.95))}, longest {int(R.copies.max())}")
    for u, x in R.groupby(R.unit.str.upper().map(lambda b: "A or T" if b in "AT" else "C or G")):
        w(f"   runs of {u}: {len(x):,} ({100 * len(x) / len(R):.1f}%)")
w("")
w("6. What the branches show at the changes (the rule does not ask)")
w(f"   {'part':<11} {'kind':<16} {'changes':>9}" + "".join(f" {h.replace('_', ' '):>34}" for h in BC))
for r in BT.itertuples(index=False):
    d = r._asdict()
    w(f"   {d['part']:<11} {d['kind']:<16} {d['changes']:>9,}" + "".join(f" {d[h]:>34,}" for h in BC))
keep = C[C.keep > 0]
w(f"   changes at which at least one branch keeps the reference: {len(keep):,} of {len(C):,} ({100 * len(keep) / len(C):.2f}%)")
for k, x in KP.groupby("kind", sort=False):
    w(f"      {k}: " + ", ".join(f"{r.keepers} ({r.changes:,})" for r in x.itertuples()))
w("")
w(f"7. The correction (reads at any mapping quality: {a.setting}) and the central setting of the measurement ({a.central_setting})")
for comp, x in SET.groupby("comparison", sort=False):
    w(f"   {comp}")
    for k, y in x.groupby("kind", sort=False):
        for r in y.itertuples():
            w(f"      {k:<16} {r.sites:>9,}   {r.what}")
        if k == "all kinds":
            w(f"      {k:<16} {int(y.sites.sum()):>9,}   in all")
w("")
ok = WT[WT.end - WT.start == W]
w(f"8. Along the chromosomes: windows of {W:,} bp ({len(WT):,} windows, {len(ok):,} of full length)")
for name in ["changes"] + [c for c, _ in CLASSES]:
    v = ok[name].to_numpy()
    w(f"   {name:<18} per full window: median {np.median(v):.0f}, 5% of windows under {np.percentile(v, 5):.0f}, 95% up to "
      f"{np.percentile(v, 95):.0f}, most {v.max():.0f}; windows without one: {int((v == 0).sum()):,}")
none = ok[ok.changes == 0]
w(f"   full windows without a change: {len(none):,}, of which {int((none.bases_n_or_in_a_stretch >= 0.9 * W).sum()):,} are N or in a stretch "
  f"for nine tenths of their length or more")
w("   the ten windows with most changes")
for r in WT.sort_values("changes", ascending=False).head(10).itertuples():
    w(f"      {r.seq:<24} {r.start:>11,} to {r.end:>11,}   {r.changes:>5,} changes   ({r.runs_of_one_base:,} in runs, "
      f"{r.substitutions:,} substitutions, {r.other_indels:,} other indels; {r.bases_n_or_in_a_stretch:,} bases N or in a stretch)")
w("")
w("9. Changes that are not made because they touch the same bases as another change")
w(f"   {len(O):,} sites" + ("" if not len(O) else ": " + ", ".join(f"{n:,} {k}" for k, n in O.kind.value_counts().items())))
for r in O.head(40).itertuples():
    w(f"      {r.seq:<24} {r.pos:>11,}   {r.ref} > {r.alt}   ({r.kind}; touches the change at {r.touches_the_change_at:,})")
if len(O) > 40:
    w(f"      ... and {len(O) - 40:,} more: see the table")
w("")
w("10. Changes beside a site that was not changed (a site at which at least the lowest share of the table of sites does not show the reference)")
for d in sorted(a.near):
    x = NEAR[NEAR.distance <= d]
    w(f"   within {d} base{'s' if d > 1 else ''}: {len(x):,} changes" + ("" if not len(x) else " ("
      + ", ".join(f"{int((x.kind == k).sum()):,} of the {int((C.kind == k).sum()):,} of kind {k}" for k in ALL_KINDS if (C.kind == k).any()) + ")"))
if len(NEAR):
    w(f"   why the site beside was not changed (within {far} bases)")
    for (why, kind), n in NEAR.groupby(["why_not_changed", "site_not_changed_kind"]).size().sort_values(ascending=False).items():
        w(f"      {n:>6,}   {kind}: {why}")
w("")
w("11. Depth of the sites that pass the two shares and are of a kind that is changed (relative to the usual depth)")
dh = DP[DP.part == "haplotypes"]
q = dh.relative_depth.quantile([0.05, 0.25, 0.5, 0.75, 0.95])
w(f"   haplotypes: {len(dh):,} sites; median {q[0.5]:.2f}, half of them between {q[0.25]:.2f} and {q[0.75]:.2f}, "
  f"nine tenths between {q[0.05]:.2f} and {q[0.95]:.2f}")
peak = DEPTH.loc[DEPTH.sites.idxmax()]
w(f"   the class of 0.1 with most sites: {peak.relative_depth_from} to {peak.relative_depth_to} ({int(peak.sites):,} sites)")
lo = dh[dh.relative_depth < a.depth_low]
w(f"   under the lower limit of {a.depth_low:g}: {len(lo):,} ({pct(len(lo), len(dh))} of them); "
  + ", ".join(f"{n:,} {g}" for g, n in lo.group.value_counts().items()))
w(f"      of those, at {a.depth_low / 2:g} or more: {int((lo.relative_depth >= a.depth_low / 2).sum()):,}")
w(f"   all parts, with the organelles: {int((DP.relative_depth < a.depth_low).sum()):,} under the lower limit, "
  f"{int((DP.relative_depth > a.depth_high).sum()):,} over the upper limit of {a.depth_high:g}")
w("   by kind                    sites   median depth   under the lower limit")
for k in dp_kinds:
    x = dh[dh.kind == k]
    if len(x):
        w(f"      {k:<20} {len(x):>8,}   {x.relative_depth.median():>12.2f}   {int((x.relative_depth < a.depth_low).sum()):>8,} "
          f"({pct(int((x.relative_depth < a.depth_low).sum()), len(x))})")
w("   runs of one base, by the number of bases that the change adds or takes away")
rr = dh[dh.kind == "run of one base"]
for n in (1, 2, 3, 4, 5):
    x = rr[(rr.length == n) if n < 5 else (rr.length >= n)]
    if len(x):
        w(f"      {str(n) + (' or more' if n == 5 else ''):<20} {len(x):>8,}   {x.relative_depth.median():>12.2f}   "
          f"{int((x.relative_depth < a.depth_low).sum()):>8,} ({pct(int((x.relative_depth < a.depth_low).sum()), len(x))})")
w("   runs of one base, by the length of the run in the old reference")
for n in range(8, 17):
    x = rr[pd.to_numeric(rr.copies_in_reference, errors="coerce") == n]
    if len(x):
        w(f"      {n:<20} {len(x):>8,}   {x.relative_depth.median():>12.2f}   "
          f"{int((x.relative_depth < a.depth_low).sum()):>8,} ({pct(int((x.relative_depth < a.depth_low).sum()), len(x))})")
w("   (the depth of an insertion or deletion is that of the base before it. Fewer reads are counted beside a run than")
w("   elsewhere, the fewer the longer the run, so these sites lie below the usual depth.)")
w("")
w("12. The same sites by class of depth, and what the k-mers of the reads say (Merfin; classes split at the limits of the rule")
w(f"    and at the lower limits that were tried: {', '.join(f'{x:g}' for x in sorted(a.depth_limits))})")
w(f"   {'kind':<34} {'relative depth':<14} {'sites':>8} {'changed':>8} {'Merfin asked':>13} {'keeps the alternative':>22}")
for r in DK.itertuples():
    if r.sites_that_pass_both_shares:
        share = f" ({r.kept_pct_of_asked}%)" if r.asked_of_merfin else ""
        w(f"   {r.kind:<34} {r.relative_depth:<14} {r.sites_that_pass_both_shares:>8,} {r.changed:>8,} {r.asked_of_merfin:>13,} "
          f"{str(format(r.kept_by_merfin, ',')) + share:>22}")
for L in sorted(set(float(x) for x in a.depth_limits) | {float(a.depth_low)}):
    x = DP[DP.relative_depth < L]
    w(f"   under {L:g}: {len(x):,} sites that pass both shares ("
      + ", ".join(f"{int((x.kind == k).sum()):,} {k}" for k in dp_kinds)
      + f"; {int(x.group.isin(['chromosomes', 'unplaced']).sum()):,} in the haplotypes outside the stretches that are not used)")
w("   (Merfin was asked about the sites listed under the central setting of the measurement. It keeps an alternative if the")
w("   k-mers of the reads fit the sequence better with it. It judges with fewer k-mers where depth is low.)")
open(a.summary, "w").write("\n".join(out) + "\n")

# ---------------------------------------------------------------------------------------- figures
BLUE, ORANGE, GREEN, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, MUTED, SOFT, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 7.5, "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight"})


def short(name):
    return name.replace("_RagTag", "").replace("_", " ")


# 1. along the chromosomes
by_hap = [[s for s in chroms if seq_class[s].startswith(h + ":")] for h in a.haplotypes]
nrows, ncols = max(len(v) for v in by_hap), len(by_hap)
per_mbp = {s: (1e6 * x.runs_of_one_base / (x.end - x.start)).to_numpy() for s, x in WT.groupby("seq")}
full = np.concatenate([per_mbp[s][:-1] for s in chroms if len(per_mbp[s]) > 1] or [np.array([1.0])])
top = float(np.ceil(max(full.max(), 1) / 10) * 10)
fig, axes = plt.subplots(nrows, ncols, figsize=(6.6 * ncols, 1.0 * nrows + 1.5), sharex=True, sharey=True, squeeze=False)
lanes = [("substitution", ORANGE, -0.17, -0.04), ("other indel", GREEN, -0.34, -0.21)]
for col, seqs in enumerate(by_hap):
    for row in range(nrows):
        ax = axes[row, col]
        if row >= len(seqs):
            ax.axis("off")
            continue
        s = seqs[row]
        x = WT[WT.seq == s]
        for b, e in stretches.get(s, ()):
            ax.axvspan(b / 1e6, e / 1e6, color=LIGHT, lw=0, zorder=0)
        ax.bar(x.start / 1e6, per_mbp[s], width=(x.end - x.start) / 1e6, align="edge", color=BLUE, linewidth=0, zorder=2)
        here = C[C.seq == s]
        for kind, colour, lo, hi in lanes:
            p = here.pos[here.kind == kind].to_numpy() / 1e6
            ax.vlines(p, lo * top, hi * top, color=colour, lw=0.7, zorder=3)
        ax.axhline(0, color=MUTED, lw=0.5, zorder=4)
        ax.plot([old_fai[s] / 1e6] * 2, [-0.36 * top, 0.25 * top], color=MUTED, lw=0.6, zorder=4)      # the end of the chromosome
        ax.set_ylim(-0.38 * top, top)
        ax.set_yticks([0, top])
        ax.set_ylabel(short(s), rotation=0, ha="right", va="center", fontsize=8, color=INK, labelpad=6)
        for side in ("top", "right", "bottom"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="x", length=0 if row < len(seqs) - 1 else 3)
    axes[len(seqs) - 1, col].set_xlabel(f"Position in the old reference ({a.old_name}), Mbp")
    axes[len(seqs) - 1, col].spines["bottom"].set_visible(True)
axes[0, 0].set_xlim(0, max(old_fai[s] for s in chroms) / 1e6 * 1.005)
n_kind = C[C.seq.isin(chroms)].kind.value_counts()
handles = [Patch(color=BLUE, label=f"Length changes in runs of one base, per Mbp, in windows of {W / 1e6:g} Mbp "
                                   f"({n_kind.get('run of one base', 0):,}; the axis goes from 0 to {top:g})"),
           Line2D([], [], color=ORANGE, marker="|", ls="", ms=9, mew=1.2, label=f"Substitution, one mark each ({n_kind.get('substitution', 0):,})"),
           Line2D([], [], color=GREEN, marker="|", ls="", ms=9, mew=1.2,
                  label=f"Other insertion or deletion, one mark each ({n_kind.get('other indel', 0):,})"),
           Patch(color=LIGHT, label="Masked or excluded stretch")]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
fig.suptitle(f"Where the reference was changed: the {len(chroms)} chromosomes ({int(C.seq.isin(chroms).sum()):,} of the {len(C):,} changes)",
             fontsize=11, color=INK, x=0.02, ha="left", y=0.995)
fig.tight_layout(rect=(0, 0.055, 1, 0.985), h_pad=0.25, w_pad=1.5)
fig.savefig(a.chromosomes_figure)
plt.close(fig)

# 2. what was changed
fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), gridspec_kw=dict(width_ratios=[1.15, 1, 1]))
ax = axes[0]
cap = int(R.copies.quantile(0.999)) if len(R) else 1
lengths = np.arange(int(R.copies.min()) if len(R) else 1, cap + 1)
series = [("One base longer", BLUE, R.signed == 1), ("Two or more bases longer", YELLOW, R.signed > 1),
          ("Shorter", ORANGE, R.signed < 0)]
for j, (label, colour, sel) in enumerate(series):
    v = R.copies[sel].clip(upper=cap).value_counts().reindex(lengths, fill_value=0)
    ax.bar(lengths + (j - 1) * 0.28, v, width=0.26, color=colour, linewidth=0, label=f"{label} ({int(sel.sum()):,})")
ax.set_xticks([int(x) for x in lengths if int(x) % 2 == 0])
ax.set_xlabel(f"Length of the run in the old reference, bases (the last bar: {cap} or more)")
ax.set_ylabel("Changes")
ax.set_title("Changes in runs of one base", fontsize=9.5, color=INK, loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)
ax = axes[1]
D = S[S.status.isin(["changed", "touches another change"]) | S.outcome.str.startswith("relative depth")]
rel = pd.to_numeric(D.relative_depth).to_numpy()
edges = 2.0 ** np.arange(-4, 4.01, 0.125)
rel = np.clip(rel, edges[0] * 1.001, edges[-1] * 0.999)
inside = (rel >= a.depth_low) & (rel <= a.depth_high)
ax.hist(rel[inside], bins=edges, color=BLUE, linewidth=0, label=f"Within the limits ({int(inside.sum()):,})")
ax.hist(rel[~inside], bins=edges, color=SOFT, linewidth=0,
        label=f"Outside: not changed ({int((rel < a.depth_low).sum()):,} under {a.depth_low:g}, {int((rel > a.depth_high).sum()):,} over {a.depth_high:g})")
for v in (a.depth_low, a.depth_high):
    ax.axvline(v, color=INK, lw=0.8, ls=(0, (4, 3)))
ax.set_xscale("log", base=2)
ax.set_xticks([2.0 ** i for i in range(-4, 5)])
ax.set_xticklabels([f"{2.0 ** i:g}" for i in range(-4, 5)])
ax.set_yscale("log")
ax.set_xlabel("Depth of the site / usual depth (ends: that or beyond)")
ax.set_ylabel("Sites (log scale)")
ax.set_title("Depth of the sites that pass the two shares", fontsize=9.5, color=INK, loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)
ax = axes[2]
x = ST[ST.sequence.isin(chroms)].iloc[::-1]
colours = {h: c for h, c in zip(a.haplotypes, [BLUE, ORANGE, GREEN, YELLOW])}
ax.barh([short(s) for s in x.sequence], x.changes_per_mbp_not_n.astype(float), height=0.72, linewidth=0,
        color=[colours[c.partition(":")[0]] for c in x.sequence_class])
ax.set_xlabel("Changes per Mbp that is not N")
ax.set_title("Changes on each chromosome", fontsize=9.5, color=INK, loc="left")
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(color=colours[h], label=f"Haplotype {h}") for h in a.haplotypes], frameon=False, fontsize=8,
          loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=len(a.haplotypes))
for ax in axes:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
fig.suptitle(f"The changes of the correction ({len(C):,} changes, {a.old_name} to {a.new_name})", fontsize=11, color=INK, x=0.02, ha="left", y=0.995)
fig.tight_layout(rect=(0, 0, 1, 0.97), w_pad=2.5)
fig.savefig(a.figure)
