#!/usr/bin/env python
"""Hash-by-hash comparison of the Mash sketches of the 48 libraries and the assembly.

Run by stage_00_read_qc/Snakefile (rule mash_hash_analysis). By hand, from the repository root:
  python stage_00_read_qc/scripts/mash_hash_analysis.py results/stage_00_read_qc/mash/all_sketches.json \
      stage_00_read_qc/report_files/mash_library_summary.tsv stage_00_read_qc/report_files/mash_distance_matrix.tsv \
      stage_00_read_qc/report_files/mash_hash_classes_per_library.tsv > stage_00_read_qc/report_files/mash_hash_analysis.txt

Arguments:
  1  the sketches as JSON (`mash info -d all.msh`)
  2  mash_library_summary.tsv (from mash_report.py)
  3  mash_distance_matrix.tsv (from mash_report.py)
  4  output table, one row per library
The text report goes to standard output.

A sketch holds the smallest hashes (here 10,000) of a set of k-mers. Below the smallest "largest hash"
of any sketch (T), every sketch is complete. So the hashes below T are the same random sample of k-mers
in every set, and each can be scored present or absent, library by library. For a library "present"
means seen at least twice in its reads (the sketches were made with -m 2).
"""
import json
import sys
from collections import Counter
from itertools import combinations

import numpy as np
import pandas as pd

ASSEMBLY = "joined_genome"
dump_file, summary_file, matrix_file, out_table = sys.argv[1:5]

J = json.load(open(dump_file))
S = {s["name"]: np.array(s["hashes"], dtype=np.uint64) for s in J["sketches"]}
summ = pd.read_csv(summary_file, sep="\t", keep_default_na=False)
libs = list(summ["library"])
branch = dict(zip(summ["library"], summ["branch"]))
stem = dict(zip(summ["library"], summ["stem"].astype(str)))
runs = dict(zip(summ["library"], summ["runs"]))
depth = dict(zip(summ["library"], summ["depth_per_haplotype"].astype(float)))
branches = sorted(set(branch.values()))
members = {b: [l for l in libs if branch[l] == b] for b in branches}
by_stem = {}
for b in branches:
    by_stem.setdefault(stem[members[b][0]], []).append(b)
SISTERS = [tuple(v) for v in by_stem.values() if len(v) == 2]      # pairs of branches on one stem
rng = np.random.default_rng(1)

K, SKETCH, BITS = J["kmer"], J["sketchSize"], J["hashBits"]
T = min(int(S[n].max()) for n in libs + [ASSEMBLY])
KMERS_PER_HASH = 2 ** BITS / T        # hashes are spread evenly over 0 to 2^BITS, so each one below T stands for this many distinct k-mers
sets = {n: set(int(h) for h in S[n] if h < T) for n in libs + [ASSEMBLY, "dec", "vir"]}
ref = sets[ASSEMBLY]
count = Counter()
for n in libs:
    count.update(sets[n])
have = {h: [n for n in libs if h in sets[n]] for h in count}
non = [h for h in count if h not in ref]

print("1. The sample of k-mers")
print(f"threshold T = {T}; assembly hashes below T: {len(ref)}")
print(f"  of which in the decipiens-like haplotype only {len(ref & sets['dec'] - sets['vir'])}, "
      f"virginea-like only {len(ref & sets['vir'] - sets['dec'])}, both {len(ref & sets['dec'] & sets['vir'])}")
print(f"  hashes seen in at least one library: {len(count)}; of those not in the assembly: {len(non)}")
print(f"  one hash below T stands for about {KMERS_PER_HASH:,.0f} distinct k-mers, "
      f"so the assembly has about {len(ref) * KMERS_PER_HASH / 1e6:,.0f} million distinct {K}-mers")

# ---------------------------------------------------------------- assembly k-mers
ref_n = np.array([count.get(h, 0) for h in ref])
print(f"\n2. Assembly k-mers by the number of libraries that have them (of {len(libs)})")
for lo, hi in [(0, 0), (1, 12), (13, 36), (37, len(libs) - 1), (len(libs), len(libs))]:
    k = int(((ref_n >= lo) & (ref_n <= hi)).sum())
    print(f"  {lo:>2}-{hi:<2} libraries: {k:>5}  ({100*k/len(ref):.2f}%)")

# ---------------------------------------------------------------- k-mers not in the assembly
non_n = np.array([count[h] for h in non])
print(f"\n3. K-mers not in the assembly, seen at least twice in at least one library: {len(non)}")
for lo, hi in [(1, 1), (2, 3), (4, 12), (13, 36), (37, len(libs) - 1), (len(libs), len(libs))]:
    k = int(((non_n >= lo) & (non_n <= hi)).sum())
    print(f"  in {lo:>2}-{hi:<2} libraries: {k:>5}")
two3 = [h for h in non if 2 <= count[h] <= 3]
one_branch = Counter(branch[have[h][0]] for h in two3 if len({branch[n] for n in have[h]}) == 1)
print(f"  of the {len(two3)} in 2-3 libraries, all from one branch: {sum(one_branch.values())}  "
      f"by branch: {dict(sorted(one_branch.items()))}")

rows = []
for n in libs:
    s = sets[n]
    nonref = s - ref
    priv = sum(1 for h in nonref if count[h] == 1)
    br = sum(1 for h in nonref if count[h] >= 2 and {branch[m] for m in have[h]} == {branch[n]})
    wide = sum(1 for h in nonref if count[h] >= 37)
    rows.append(dict(library=n, branch=branch[n], stem=stem[n], runs=runs[n], depth_per_haplotype=round(depth[n], 2),
                     hashes_below_T=len(s), in_assembly=len(s & ref), assembly_missed=len(ref - s),
                     not_in_assembly=len(nonref), not_in_assembly_pct=round(100 * len(nonref) / len(s), 2),
                     private=priv, own_branch_only=br, in_37_or_more=wide, other=len(nonref) - priv - br - wide))
t = pd.DataFrame(rows)
# sequence not in the assembly beyond what a typical library has, in Mbp of distinct k-mers seen at least twice
t["not_in_assembly_excess_mbp"] = ((t["not_in_assembly"] - t["not_in_assembly"].median()) * KMERS_PER_HASH / 1e6).round(1)
t.to_csv(out_table, sep="\t", index=False)
share = t["not_in_assembly_pct"]
print(f"  share of a library's hashes that are not in the assembly: median {share.median():.2f}%, "
      f"range {share.min():.2f}% to {share.max():.2f}%")
print("  highest: " + ", ".join(f"{r.library} {r.not_in_assembly_pct:.2f}%" for r in t.nlargest(8, "not_in_assembly_pct").itertuples()))
print(f"  the same as sequence beyond the median library ({t['not_in_assembly'].median():.0f} hashes), in Mbp of distinct k-mers: "
      + ", ".join(f"{r.library} {r.not_in_assembly_excess_mbp:.0f}" for r in t.nlargest(8, "not_in_assembly").itertuples()))
print(f"  correlation of the number of private hashes with depth: {np.corrcoef(t['private'], t['depth_per_haplotype'])[0, 1]:+.2f} "
      f"(without the {5} libraries with most private hashes: "
      f"{np.corrcoef(t.nsmallest(len(t) - 5, 'private')['private'], t.nsmallest(len(t) - 5, 'private')['depth_per_haplotype'])[0, 1]:+.2f})")
x = summ.set_index("library").loc[libs]
for col, label in [("gc_pct", "GC content"), ("q30_pct", "share of bases at Q30 or above"), ("depth_per_haplotype", "depth")]:
    print(f"  correlation of that share with {label}: {np.corrcoef(share, x[col].astype(float))[0, 1]:+.2f}")
print(f"  correlation of the number of assembly hashes a library misses with depth: "
      f"{np.corrcoef(t['assembly_missed'], x['depth_per_haplotype'].astype(float))[0, 1]:+.2f}")
print("\n  per library (hashes below T):")
print("  " + t.to_string(index=False).replace("\n", "\n  "))

# ---------------------------------------------------------------- distances: each library's own effect, and what is left
D = pd.read_csv(matrix_file, sep="\t", index_col=0, keep_default_na=False).loc[libs, libs].values.astype(float)
n = len(libs)
iu = [(i, j) for i in range(n) for j in range(i + 1, n)]
A = np.zeros((len(iu), n))
y = np.zeros(len(iu))
for r, (i, j) in enumerate(iu):
    A[r, i] = A[r, j] = 1
    y[r] = D[i, j]
a, *_ = np.linalg.lstsq(A, y, rcond=None)
resid = y - A @ a
# Change in Mash distance when one more hash is shared. Mash distance is -ln(2j / (1 + j)) / k with
# j = shared hashes / sketch size, so the change is 1 / (k j (1 + j)) per unit of j. Taken at the median distance.
j_med = 1 / (2 * np.exp(K * np.median(y)) - 1)
HASH = 1 / (K * j_med * (1 + j_med)) / SKETCH
res = dict(zip(iu, resid))
idx = {l: i for i, l in enumerate(libs)}
R = lambda p, q: res[(min(idx[p], idx[q]), max(idx[p], idx[q]))]

print("\n4. Distances: a model with one number per library, d_ij = a_i + a_j")
print(f"  R^2 = {1 - resid.var()/y.var():.4f}; residual SD = {resid.std():.2e} (one hash is about {HASH:.1e})")
print(f"  correlation of a_i with depth: {np.corrcoef(a, [depth[l] for l in libs])[0, 1]:+.3f}")
kind = []
for i, j in iu:
    bi, bj = branch[libs[i]], branch[libs[j]]
    if bi == bj:
        kind.append("same branch")
    elif stem[libs[i]] == stem[libs[j]]:
        kind.append("different branches of one stem")
    elif runs[libs[i]] == runs[libs[j]]:
        kind.append("same sequencing batch")
    else:
        kind.append("different batch")
kind = np.array(kind)
print("  mean residual by kind of pair, in hashes (negative = more alike than the two libraries' own numbers predict):")
for k in ["same branch", "different branches of one stem", "same sequencing batch", "different batch"]:
    m = kind == k
    print(f"    {k:<31} n={m.sum():>4}  mean {resid[m].mean()/HASH:+7.1f}  SD {resid[m].std()/HASH:.1f}")
obs = resid[kind == "same branch"].mean()
bl = [branch[l] for l in libs]
perm = []
for _ in range(2000):
    pb = [bl[k] for k in rng.permutation(n)]
    perm.append(resid[np.array([pb[i] == pb[j] for i, j in iu])].mean())
print(f"  same-branch mean {obs/HASH:+.1f} hashes; shuffling libraries among branches 2000 times gives "
      f"{np.mean(perm)/HASH:+.1f} +/- {np.std(perm)/HASH:.1f}; share of shuffles as low: {np.mean(np.array(perm) <= obs):.4f}")
print("  mean residual of the pairs within each branch (hashes):")
print("    " + "  ".join(f"{b} {np.mean([R(p, q) for p, q in combinations(members[b], 2)])/HASH:+.0f}" for b in branches))
print("  mean residual between the two branches of one stem (9 pairs each, hashes):")
for b1, b2 in SISTERS:
    v = [R(p, q) for p in members[b1] for q in members[b2]]
    print(f"    stem {stem[members[b1][0]]}, {b1}-{b2}: {np.mean(v)/HASH:+.0f} (range {min(v)/HASH:+.0f} to {max(v)/HASH:+.0f})")
allb = {(b1, b2): np.mean([R(p, q) for p in members[b1] for q in members[b2]]) / HASH for b1, b2 in combinations(branches, 2)}
v = np.array(list(allb.values()))
print(f"  all {len(v)} pairs of different branches: mean {v.mean():+.1f}, SD {v.std():.1f}, min {v.min():+.0f}, max {v.max():+.0f}")
print("  the ten most alike pairs of branches: " + ", ".join(f"{k[0]}-{k[1]} {x_:+.0f}" for k, x_ in sorted(allb.items(), key=lambda kv: kv[1])[:10]))

# ---------------------------------------------------------------- non-assembly k-mers shared by groups
def between(b1, b2):
    """Non-assembly hashes found only in the libraries of two branches, with both branches represented."""
    g = set(members[b1] + members[b2])
    return sum(1 for h in non if set(have[h]) <= g and {branch[l] for l in have[h]} == {b1, b2})

print("\n5. K-mers not in the assembly that are shared by a group of libraries and found nowhere else")
print("  in at least two leaves of a branch:")
print("    " + "  ".join(f"{b} {sum(1 for h in non if len(have[h]) >= 2 and set(have[h]) <= set(members[b]))}" for b in branches))
print("  in the two branches of one stem, both branches represented:")
for b1, b2 in SISTERS:
    print(f"    stem {stem[members[b1][0]]}, {b1} and {b2}: {between(b1, b2)}")
ctrl = [between(b1, b2) for b1, b2 in combinations(branches, 2) if (b1, b2) not in SISTERS]
print(f"  the same count for all {len(ctrl)} pairs of branches on different stems: median {np.median(ctrl):.0f}, "
      f"95th percentile {np.percentile(ctrl, 95):.0f}, max {max(ctrl)}")

mid = [h for h in non if 4 <= len(have[h]) <= 36]
per_lib = Counter(l for h in mid for l in have[h])
print(f"\n  non-assembly hashes found in 4 to 36 libraries: {len(mid)}. Number carried by each library:")
print("    " + "  ".join(f"{l} {per_lib[l]}" for l in libs))
by_runs = Counter()
for h in mid:
    rr = {runs[l] for l in have[h]}
    by_runs["both batches" if len(rr) > 1 else "runs " + next(iter(rr))] += 1
print("    by sequencing batch of the libraries that carry them:", dict(by_runs))

# ---------------------------------------------------------------- assembly k-mers missing from a whole branch
def missing_all(group):
    g = set(group)
    return sum(1 for h in ref if not (set(have.get(h, [])) & g) and len(set(have.get(h, [])) - g) >= len(libs) - 8)

print(f"\n6. Assembly k-mers missing from all three leaves of a branch but present in at least {len(libs) - 8} of the other {len(libs) - 3} libraries")
print("    " + "  ".join(f"{b} {missing_all(members[b])}" for b in branches))
# control: three libraries of similar depth, each from a different branch
order = sorted(libs, key=lambda l: depth[l])
rank = {l: i for i, l in enumerate(order)}
ctrl = {b: [] for b in branches}
for b in branches:
    for _ in range(200):
        pick = []
        for l in members[b]:
            lo, hi = max(0, rank[l] - 4), min(len(order), rank[l] + 5)
            cands = [c for c in order[lo:hi] if branch[c] != b and branch[c] not in {branch[p] for p in pick}]
            pick.append(str(rng.choice(cands)))
        ctrl[b].append(missing_all(pick))
print("  the same count for three libraries of similar depth from three other branches (median, 95th percentile of 200 draws):")
print("    " + "  ".join(f"{b} {np.median(ctrl[b]):.0f},{np.percentile(ctrl[b], 95):.0f}" for b in branches))
