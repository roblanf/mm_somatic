#!/usr/bin/env python
"""Does a library hold reads of another branch? Every library against sites that are private to
one branch or to a small group of branches.

Run by stage_01_genome/Snakefile (rules lib_check_sites, lib_check_table, lib_watched). Nothing
here names a library, a branch, a sequence or a position.

THE WORDS
  pattern   in the site table of the disagreements, one letter per branch: A if every read of
            the branch showed the alternative, R if every read showed the reference
  group     the branches with A in a pattern
  type      a library has a group's type at a site if its read shows the alternative
  own       a group is a library's own if the library's branch is in it

sites   picks the sites: substitutions on the chromosomes whose pattern has only A and R, with
        A in at least one and at most --max-branches branches. A group with fewer than
        --min-sites such sites is left out. Of the others, at most --max-sites, evenly spaced
        through the table.
table   counts, for every library and group, the reads with the alternative and all reads at the
        group's sites (bcftools mpileup has applied the limits on mapping and base quality).
        A library is listed for a group if at least --flag-min-reads reads, and at least the
        share --flag-min-share of its reads there, are not what its branch should show: the
        alternative at a group that is not its own, or another base at a group that is.
watched one row per library that is not used, that differs from its branch in depth (the leaf
        check of the mapping), or that this check lists; with the evidence of each, and the
        decision from config/libraries_watched.tsv if there is one.
"""
import argparse
import csv
import gzip
import subprocess
import sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("step", choices=["sites", "table", "watched"])
ap.add_argument("--libraries", required=True)
ap.add_argument("--not-used", required=True)
ap.add_argument("--site-table")
ap.add_argument("--max-branches", type=int)
ap.add_argument("--min-sites", type=int)
ap.add_argument("--max-sites", type=int)
ap.add_argument("--sites")
ap.add_argument("--regions")
ap.add_argument("--bcf", nargs="+")
ap.add_argument("--flag-min-reads", type=int)
ap.add_argument("--flag-min-share", type=float)
ap.add_argument("--groups-table")
ap.add_argument("--libraries-table")
ap.add_argument("--summary")
ap.add_argument("--leaf-check")
ap.add_argument("--decisions")
ap.add_argument("--watched")
a = ap.parse_args()

lib_rows = list(csv.DictReader(open(a.libraries), delimiter="\t"))
not_used = {r["library"]: r for r in csv.DictReader(open(a.not_used), delimiter="\t")}
branch = {r["library"]: r["branch"] for r in lib_rows}
branches = sorted({r["branch"] for r in lib_rows if r["library"] not in not_used})      # the order of the pattern
SEP = "" if all(len(b) == 1 for b in branches) else "+"                                  # a group is named by its branches

if a.step == "sites":
    by = defaultdict(list)
    with gzip.open(a.site_table, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        c = {k: h.index(k) for k in ("seq", "pos", "group", "kind", "ref", "alt", "pattern")}
        for line in f:
            r = line.rstrip("\n").split("\t")
            p = r[c["pattern"]]
            if r[c["group"]] != "chromosomes" or r[c["kind"]] != "substitution" or set(p) - set("AR") or not 1 <= p.count("A") <= a.max_branches:
                continue
            if len(p) != len(branches):
                sys.exit(f"a pattern has {len(p)} letters and there are {len(branches)} branches in use")
            by[p].append((r[c["seq"]], r[c["pos"]], r[c["ref"]], r[c["alt"]]))
    kept = []
    for p, rows in by.items():
        if len(rows) < a.min_sites:
            continue
        step = max(1.0, len(rows) / a.max_sites)
        group = SEP.join(b for b, x in zip(branches, p) if x == "A")
        i = 0.0
        while int(i) < len(rows) and sum(1 for k in kept if k[4] == group) < a.max_sites:
            kept.append(rows[int(i)] + (group, p))
            i += step
    kept.sort(key=lambda k: (k[0], int(k[1])))
    with open(a.sites, "w") as out, open(a.regions, "w") as reg:
        out.write("seq\tpos\tref\talt\tgroup\tpattern\n")
        for k in kept:
            out.write("\t".join(k) + "\n")
            reg.write(f"{k[0]}\t{k[1]}\n")
    n = defaultdict(int)
    for k in kept:
        n[k[4]] += 1
    print(f"{len(by):,} patterns with A in 1 to {a.max_branches} branches; {len(n)} groups with {a.min_sites} sites or more; {len(kept):,} sites kept")
    print("sites in the table and kept, per group: " + ", ".join(f"{g} {len(by[next(p for p in by if SEP.join(b for b, x in zip(branches, p) if x == 'A') == g)]):,}/{n[g]}" for g in sorted(n, key=lambda g: (len(g), g))))
    sys.exit(0)

if a.step == "table":
    sites = {(r["seq"], int(r["pos"])): r for r in csv.DictReader(open(a.sites), delimiter="\t")}
    alt = defaultdict(lambda: defaultdict(int))
    reads = defaultdict(lambda: defaultdict(int))
    n_sites = defaultdict(int)
    samples = None
    for bcf in a.bcf:
        s = subprocess.run(["bcftools", "query", "-l", bcf], capture_output=True, text=True, check=True).stdout.split()
        samples = samples or s
        if s != samples:
            sys.exit("the pileups do not hold the same libraries in the same order")
        text = subprocess.run(["bcftools", "query", "-e", "INFO/INDEL=1", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n", bcf],
                              capture_output=True, text=True, check=True).stdout
        for line in text.splitlines():
            c = line.split("\t")
            site = sites.get((c[0], int(c[1])))
            if site is None:
                continue
            alleles = [c[2]] + c[3].split(",")
            j = alleles.index(site["alt"]) if site["alt"] in alleles else None
            n_sites[site["group"]] += 1
            for lib, cell in zip(samples, c[4:]):
                ad = [int(x) if x != "." else 0 for x in cell.split(",")]
                alt[site["group"]][lib] += ad[j] if j is not None and j < len(ad) else 0
                reads[site["group"]][lib] += sum(ad)
    groups = sorted(n_sites, key=lambda g: (len(g), g))
    pats = {r["group"]: r["pattern"] for r in sites.values()}
    members = {g: {b for b, x in zip(branches, pats[g]) if x == "A"} for g in groups}
    listed = []
    with open(a.groups_table, "w") as out:
        out.write("library\tbranch\tused\tgroup\town_group\tsites\treads\treads_with_alternative\talternative_pct\tlisted\n")
        for lib in samples:
            for g in groups:
                n, x = reads[g][lib], alt[g][lib]
                own = branch[lib] in members[g]
                wrong = n - x if own else x
                flag = n > 0 and wrong >= a.flag_min_reads and wrong >= a.flag_min_share * n
                if flag:
                    listed.append((lib, g, own, wrong, n))
                out.write("\t".join(map(str, [lib, branch[lib], "no" if lib in not_used else "yes", g, "yes" if own else "no", n_sites[g], n, x,
                                              f"{100 * x / n:.2f}" if n else "", "yes" if flag else "no"])) + "\n")
    worst, lacks = {}, {}
    with open(a.libraries_table, "w") as out:
        out.write("library\tbranch\tused\town_groups\town_reads\town_reads_with_alternative\town_alternative_pct\t"
                  "highest_other_group\tother_reads\tother_reads_with_alternative\tother_alternative_pct\tlisted_for\n")
        for lib in samples:
            own = [g for g in groups if branch[lib] in members[g]]
            on, ox = sum(reads[g][lib] for g in own), sum(alt[g][lib] for g in own)
            others = [(alt[g][lib] / reads[g][lib], g) for g in groups if g not in own and reads[g][lib]]
            share, g = max(others) if others else (0.0, "")
            worst[lib] = 100 * share
            lacks[lib] = 100 * (on - ox) / on if on else 0.0
            mine = "; ".join(f"{'lacks the type of its own group' if o else 'has the type of'} {gg}: {w:,} of {n:,} reads ({100 * w / n:.1f}%)"
                             for l, gg, o, w, n in listed if l == lib)
            out.write("\t".join(map(str, [lib, branch[lib], "no" if lib in not_used else "yes", " ".join(own), on, ox, f"{100 * ox / on:.2f}" if on else "",
                                          g, reads[g][lib] if g else "", alt[g][lib] if g else "", f"{100 * share:.2f}" if g else "", mine])) + "\n")
    used = sorted(worst[l] for l in samples if l not in not_used)
    own = sorted(lacks[l] for l in samples if l not in not_used)
    second = lambda v: f"; second highest {v[-2]:.2f}%" if len(v) > 1 else ""
    L = ["Every library against the sites that are private to one branch or to a small group of branches", "=" * 92, "",
         f"Libraries: {len(samples)} ({len(used)} in use). Groups: {len(groups)}. Sites: {sum(n_sites.values()):,}",
         "Sites per group: " + ", ".join(f"{g} {n_sites[g]}" for g in groups), "",
         f"Highest share of reads with the type of a group that is not its own, per library in use: lowest {used[0]:.2f}%, "
         f"median {used[len(used) // 2]:.2f}%, highest {used[-1]:.2f}%{second(used)}",
         f"Share of reads at the sites of its own groups that do not show the alternative, per library in use: lowest {own[0]:.2f}%, "
         f"median {own[len(own) // 2]:.2f}%, highest {own[-1]:.2f}%{second(own)}",
         f"Libraries listed (at least {a.flag_min_reads} reads and {a.flag_min_share:.0%} of the reads at a group's sites are not what the branch should show): "
         f"{len({l for l, *_ in listed})}"]
    for lib, g, own, w, n in listed:
        L.append(f"   {lib} (branch {branch[lib]}{', not used' if lib in not_used else ''}) "
                 f"{'lacks the type of its own group' if own else 'has the type of'} {g}: {w:,} of {n:,} reads ({100 * w / n:.1f}%)")
    open(a.summary, "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    sys.exit(0)

# ---------------------------------------------------------------------------------------- watched
leaf = {r["library"]: r for r in csv.DictReader(open(a.leaf_check), delimiter="\t")}
check = {r["library"]: r for r in csv.DictReader(open(a.libraries_table), delimiter="\t")}
decisions = {r["library"]: r for r in csv.DictReader(open(a.decisions), delimiter="\t")} if a.decisions else {}
order = []
for r in lib_rows:
    if r["library"] not in order:
        order.append(r["library"])
with open(a.watched, "w") as out:
    out.write("library\tbranch\tused\tdepth_where_branches_differ\treads_at_private_sites\town_type_pct\tdecision\tdecided_on\n")
    n = 0
    for lib in order:
        lf, ck = leaf.get(lib), check.get(lib)
        depth_odd = lf is not None and lf["verdict"] != "agrees with its branch"
        reads_odd = ck is not None and ck["listed_for"] != ""
        if not (lib in not_used or depth_odd or reads_odd or lib in decisions):
            continue
        n += 1
        depth = (f"{lf['verdict']}: {lf['stretches_differing']} of {lf['stretches']} stretches"
                 + (f"; agrees with {lf['other_branches_it_agrees_with']}" if lf["other_branches_it_agrees_with"] else "")) if lf else ""
        rd = (ck["listed_for"] or "not listed") if ck else ""
        d = decisions.get(lib, {})
        decision = d.get("decision") or (not_used[lib]["reason"] if lib in not_used else "none yet")
        out.write("\t".join([lib, branch[lib], "no" if lib in not_used else "yes", depth, rd, ck["own_alternative_pct"] if ck else "",
                             decision, d.get("decided_on", "")]) + "\n")
print(f"{n} libraries watched")
