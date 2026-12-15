#!/usr/bin/env python
"""Where along the chromosomes the reads disagree with the reference. Run by
stage_01_genome/Snakefile (rule dis_along).

The sites of scripts/disagreement_sites.py (central setting) are counted in windows along every
chromosome of the haplotypes, and per chromosome. The words (site, share, kind, what the
branches say) are defined at the top of that script. Sites in the masked and excluded stretches
are left out, and a window is described by the share of it that lies in such a stretch or is N.

Classes of site:
  runs_majority        length changes in runs of one base, one alternative at --majority % or more
  substitutions_high   substitutions, one alternative at --high % or more
  indels_other_high    other insertions and deletions (short repeats and the rest), the same
  clean_differences    substitutions at which every branch judges, and each agrees or keeps the
                       reference
  substitutions_middle other substitutions between 10% and --high %

  --windows   one row per window: sequence, start, end (as in a BED file), bases that are not N
              and not in a stretch, and the sites of each class
  --sequences one row per chromosome: the same, with sites per Mbp
  --summary   the spread over chromosomes and windows, as text
  --figure    one panel per class: chromosomes as rows, windows as columns
"""
import argparse
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sites", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--n-bed", required=True)
ap.add_argument("--stretches", required=True)
ap.add_argument("--sequence-classes", required=True)
ap.add_argument("--haplotypes", nargs="+", required=True)
ap.add_argument("--window", type=int, required=True)
ap.add_argument("--majority", type=float, required=True)
ap.add_argument("--high", type=float, required=True)
ap.add_argument("--min-usable", type=float, required=True, help="a window with a smaller share of usable bases is not ranked or coloured")
ap.add_argument("--windows", required=True)
ap.add_argument("--sequences", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--figure", required=True)
a = ap.parse_args()
W = a.window

seq_class = dict(line.rstrip("\n").split("\t")[:2] for line in open(a.sequence_classes) if line.strip())
fai = {f[0]: int(f[1]) for f in (line.split("\t") for line in open(a.fai))}
chroms = [s for s in fai if seq_class.get(s, "").partition(":")[0] in a.haplotypes and seq_class[s].endswith(":chromosome")]
chroms.sort(key=lambda s: (a.haplotypes.index(seq_class[s].partition(":")[0]), s))


def read_bed(path):
    d = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and not line.startswith("#"):
            d[f[0]].append((int(f[1]), int(f[2])))
    return d


# bases of every window that are N or in a masked or excluded stretch
unusable = {}
beds = [read_bed(a.n_bed), read_bed(a.stretches)]
for s in chroms:
    mask = np.zeros(fai[s], dtype=bool)
    for bed in beds:
        for b, e in bed.get(s, ()):
            mask[b:e] = True
    n = -(-fai[s] // W)
    unusable[s] = np.add.reduceat(mask, np.arange(0, fai[s], W)).astype(np.int64)[:n]

S = pd.read_csv(a.sites, sep="\t", usecols=["seq", "pos", "group", "kind", "one_alternative_pct", "branches_say", "branches_low"],
                keep_default_na=False)
S = S[(S.group == "chromosomes") & S.seq.isin(chroms)]
sub = (S.kind == "substitution").to_numpy()
run = (S.kind == "run of one base").to_numpy()
share = S.one_alternative_pct.to_numpy()
clean = sub & (S.branches_say == "branches differ").to_numpy() & (S.branches_low == 0).to_numpy()
CLASSES = [
    ("runs_majority", f"Runs of one base, {a.majority:g}% or more of the reads show one other length", run & (share >= a.majority)),
    ("substitutions_high", f"Substitutions, {a.high:g}% or more", sub & (share >= a.high)),
    ("indels_other_high", f"Other insertions and deletions, {a.high:g}% or more", ~sub & ~run & (share >= a.high)),
    ("clean_differences", "Clean differences among branches", clean),
    ("substitutions_middle", f"Other substitutions, 10 to {a.high:g}%", sub & (share >= 10) & (share < a.high) & ~clean),
]
rows = []
for s in chroms:
    n = len(unusable[s])
    here = (S.seq == s).to_numpy()
    w = ((S.pos.to_numpy()[here] - 1) // W).astype(int)
    counts = {key: np.bincount(w[mask[here]], minlength=n) for key, _, mask in CLASSES}
    for i in range(n):
        start, end = i * W, min((i + 1) * W, fai[s])
        row = dict(seq=s, start=start, end=end, usable_bases=int(end - start - unusable[s][i]))
        row.update({key: int(counts[key][i]) for key, _, _ in CLASSES})
        rows.append(row)
WT = pd.DataFrame(rows)
WT.to_csv(a.windows, sep="\t", index=False)
KEYS = [k for k, _, _ in CLASSES]
LABEL = {k: l for k, l, _ in CLASSES}
ST = WT.groupby("seq", sort=False)[["usable_bases"] + KEYS].sum().reset_index()
ST.insert(1, "haplotype", [seq_class[s].partition(":")[0] for s in ST.seq])
for k in KEYS:
    ST[k + "_per_mbp"] = (1e6 * ST[k] / ST.usable_bases).round(2)
ST.to_csv(a.sequences, sep="\t", index=False)

# --------------------------------------------------------------------------------------- summary
ok = WT[WT.usable_bases >= a.min_usable * W].copy()
out = []
w = out.append
w("Where along the chromosomes the reads disagree with the reference")
w("=================================================================")
w("")
w(f"Central setting, chromosomes of the haplotypes outside the masked and excluded stretches, windows of {W:,} bp.")
w(f"{len(WT):,} windows, of which {len(ok):,} have at least {100 * a.min_usable:g}% of their bases usable (not N, not in a stretch).")
w("")
w("1. Per haplotype: sites, and sites per Mbp of usable bases")
w(f"   {'haplotype':<10} {'usable bases':>14}" + "".join(f"   {k:>22}" for k in KEYS))
for hap, x in ST.groupby("haplotype", sort=False):
    t = x[["usable_bases"] + KEYS].sum()
    w(f"   {hap:<10} {int(t.usable_bases):>14,}" + "".join(f"   {int(t[k]):>10,} ({1e6 * t[k] / t.usable_bases:>8.2f})" for k in KEYS))
w("")
w("2. Per chromosome: sites per Mbp of usable bases")
w(f"   {'sequence':<24} {'usable bases':>14}" + "".join(f"   {k:>22}" for k in KEYS))
for r in ST.itertuples():
    w(f"   {r.seq:<24} {r.usable_bases:>14,}" + "".join(f"   {getattr(r, k + '_per_mbp'):>22.2f}" for k in KEYS))
w("   lowest and highest chromosome, and their ratio")
for k in KEYS:
    v = ST[k + "_per_mbp"]
    w(f"   {k:<24} {v.min():>8.2f} to {v.max():>8.2f}   ({v.max() / max(v.min(), 1e-9):.1f} times)")
w("")
w(f"3. Per window (the {len(ok):,} windows with enough usable bases): sites per Mbp of usable bases")
w(f"   {'class':<24} {'median':>8} {'5% of windows below':>20} {'95% below':>10} {'highest':>9}   windows without a site   share of the sites in the 5% of windows with most")
for k in KEYS:
    v = (1e6 * ok[k] / ok.usable_bases).to_numpy()
    top = np.sort(ok[k].to_numpy())[::-1][:max(1, len(ok) // 20)].sum()
    w(f"   {k:<24} {np.median(v):>8.2f} {np.percentile(v, 5):>20.2f} {np.percentile(v, 95):>10.2f} {v.max():>9.2f}   {int((ok[k] == 0).sum()):>22,}   "
      f"{100 * top / max(1, ok[k].sum()):>10.1f}%")
w("")
w("4. The ten windows with most sites of each class")
for k in KEYS:
    w(f"   {k}")
    for r in ok.sort_values(k, ascending=False).head(10).itertuples():
        w(f"      {r.seq:<24} {r.start:>11,} to {r.end:>11,}   {getattr(r, k):>6,} sites   ({1e6 * getattr(r, k) / r.usable_bases:8.1f} per Mbp of {r.usable_bases:,} usable bases)")
open(a.summary, "w").write("\n".join(out) + "\n")

# ---------------------------------------------------------------------------------------- figure
RAMP = ["#eaf3fd", "#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]
INK, MUTED, LIGHT = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 7, "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight"})
blues = matplotlib.colors.LinearSegmentedColormap.from_list("blues", RAMP)
blues.set_bad(LIGHT)
n_max = max(len(unusable[s]) for s in chroms)
fig, axes = plt.subplots(len(KEYS), 1, figsize=(12.5, 2.55 * len(KEYS)), sharex=True)
for ax, k in zip(axes, KEYS):
    grid = np.full((len(chroms), n_max), np.nan)
    for i, s in enumerate(chroms):
        x = WT[WT.seq == s]
        v = np.where(x.usable_bases >= a.min_usable * W, 1e6 * x[k] / np.maximum(x.usable_bases, 1), np.nan)
        grid[i, :len(v)] = v
    shown = np.ma.masked_invalid(grid)
    vmax = max(float(np.nanpercentile(grid, 99)), 1e6 / W)
    for i, s in enumerate(chroms):                       # the chromosome ends here: nothing beyond
        ax.add_patch(plt.Rectangle((len(unusable[s]) - 0.5, i - 0.5), n_max - len(unusable[s]), 1, color="white", lw=0, zorder=3))
    im = ax.imshow(shown, aspect="auto", cmap=blues, vmin=0, vmax=vmax, interpolation="nearest")
    ax.set_yticks(range(len(chroms)))
    ax.set_yticklabels([s.replace("_RagTag", "") for s in chroms])
    ax.set_title(f"{LABEL[k]} ({int(WT[k].sum()):,} sites)", fontsize=8.5, color=MUTED, loc="left")
    cb = fig.colorbar(im, ax=ax, pad=0.01, fraction=0.025)
    cb.set_label("Sites per Mbp", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
axes[-1].set_xlabel(f"Window along the chromosome ({W / 1e6:g} Mbp each); grey: less than {100 * a.min_usable:g}% of the window is usable")
fig.suptitle("Where along the chromosomes the reads disagree with the reference (central setting; the colour scale of a panel ends at its 99th percentile)",
             fontsize=10.5, color=INK, x=0.02, ha="left", y=0.995)
fig.tight_layout(rect=(0, 0, 1, 0.985))
fig.savefig(a.figure)
