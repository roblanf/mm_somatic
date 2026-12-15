#!/usr/bin/env python
"""Figures of where the reads disagree with the reference, from the tables of
scripts/disagreement_sites.py. Run by stage_01_genome/Snakefile (rule dis_figures).

Every figure is about the sites of the chromosomes outside the masked and excluded stretches
(group `chromosomes`). The words (site, share, kind, what the branches say) are defined at the
top of scripts/disagreement_sites.py. Nothing here names a sequence, a branch or a setting.

  --share-figure     sites by share, one panel per kind, central setting: where the sites lie
                     between 0 and 100%, under both ways of counting the share
  --cutoffs-figure   the number of sites at or above every cutoff from 50 to 100%: by kind, and
                     with the branches asked as well
  --bands-figure     what the sites in each band of share are: what the branches say, and the kind
  --filters-figure   every read cutoff that was tried against what it does to the sites: one
                     column per cutoff, one row per count
  --runs-figure      length changes in runs of one base: the share of all runs of each length at
                     which the reads show another length than the reference
  --branches-figure  the cutoffs for asking the branches, and the sites where the branches differ
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--by-share", required=True)
ap.add_argument("--cutoffs", required=True)
ap.add_argument("--bands", required=True)
ap.add_argument("--settings-table", required=True)
ap.add_argument("--runs", required=True)
ap.add_argument("--sites", required=True)
ap.add_argument("--marked", type=int, nargs="+", required=True, help="cutoffs of share (%%) that are marked in the figures")
ap.add_argument("--branch-min-reads", type=int, required=True)
ap.add_argument("--share-figure", required=True)
ap.add_argument("--cutoffs-figure", required=True)
ap.add_argument("--bands-figure", required=True)
ap.add_argument("--filters-figure", required=True)
ap.add_argument("--runs-figure", required=True)
ap.add_argument("--branches-figure", required=True)
a = ap.parse_args()

BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
RAMP = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]     # one hue, light to dark
INK, MUTED, GREY, LIGHT = "#191919", "#666666", "#b0b0b0", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False})
KINDS = ["substitution", "run of one base", "short repeat", "other indel"]
KIND_COLOUR = dict(zip(KINDS, [BLUE, ORANGE, AQUA, YELLOW]))
KIND_LABEL = {"substitution": "substitutions", "run of one base": "length changes in runs of one base",
              "short repeat": "length changes in short repeats", "other indel": "other insertions and deletions"}
MEASURE_LABEL = {"one_alternative": "reads that show one alternative", "not_reference": "reads that do not show the reference"}
GROUP = "chromosomes"

settings = pd.read_csv(a.settings_table, sep="\t", keep_default_na=False)
central = settings.setting[settings.varied == "central"].iloc[0]
BS = pd.read_csv(a.by_share, sep="\t")
CT = pd.read_csv(a.cutoffs, sep="\t")
BT = pd.read_csv(a.bands, sep="\t", dtype={"band_pct": str})
RT = pd.read_csv(a.runs, sep="\t")


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=LIGHT, lw=0.6)
    ax.set_axisbelow(True)


def mark_cutoffs(ax, label=True):
    for x in a.marked:
        ax.axvline(x, color=GREY, lw=0.7, ls=(0, (3, 3)), zorder=1)
        if label:
            ax.annotate(f"{x}", (x, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 2), textcoords="offset points",
                        ha="center", va="bottom", fontsize=7, color=MUTED)


# ------------------------------------------------------------------------------- sites by share
b = BS[(BS.setting == central) & (BS.scope == "every chunk") & (BS.group == GROUP)]
fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.6), sharex=True)
xs = np.arange(0, 101)
for ax, kind in zip(axes.ravel(), KINDS):
    for m, colour, lw in (("one_alternative", BLUE, 1.8), ("not_reference", ORANGE, 1.1)):
        v = b[(b.kind == kind) & (b.measure == m)].groupby("share_pct").sites.sum().reindex(xs, fill_value=0).to_numpy()
        ax.step(xs, np.where(v > 0, v, np.nan), where="mid", color=colour, lw=lw, label=MEASURE_LABEL[m])
        ax.plot(xs[v > 0], v[v > 0], ".", ms=2.5, color=colour)
    ax.set_yscale("log")
    mark_cutoffs(ax)
    n = int(b[(b.kind == kind) & (b.measure == "one_alternative")].sites.sum())
    ax.set_title(f"{KIND_LABEL[kind]} ({n:,} sites listed)", fontsize=8.5, color=MUTED, loc="left", pad=12)
    ax.set_ylabel("Sites per 1% of share")
    grid(ax)
for ax in axes[1]:
    ax.set_xlabel("Share of the reads at the site (%)")
axes[0, 0].legend(fontsize=8, loc="upper center", title="share =", title_fontsize=8)
fig.suptitle("Sites by the share of reads that disagree with the reference (central setting; log scale)", fontsize=10.5,
             color=INK, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(a.share_figure)
plt.close(fig)

# ------------------------------------------------------------------------------------- cutoffs
c = CT[CT.group == GROUP]
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
for ax, m in zip(axes[:2], ("one_alternative", "not_reference")):
    for kind in KINDS:
        x = c[(c.kind == kind) & (c.measure == m) & (c.branch_condition == "none")].sort_values("share_at_least_pct")
        y = x.sites.to_numpy().astype(float)
        ax.plot(x.share_at_least_pct, np.where(y > 0, y, np.nan), color=KIND_COLOUR[kind], lw=1.8, label=KIND_LABEL[kind])
    ax.set_yscale("log")
    mark_cutoffs(ax)
    ax.set_xlabel("Cutoff: share at least (%)")
    ax.set_ylabel("Sites at or above the cutoff")
    ax.set_title(f"share = {MEASURE_LABEL[m]}", fontsize=8.5, color=MUTED, loc="left", pad=12)
    grid(ax)
axes[0].legend(fontsize=8, loc="upper center", bbox_to_anchor=(1.1, -0.2), ncol=2)
ax = axes[2]
x0 = c[(c.measure == "one_alternative") & (c.branch_condition == "none")].groupby("share_at_least_pct").sites.sum()
ax.plot(x0.index, x0.to_numpy(), color=GREY, lw=1.8, label="branches not asked")
e = c[(c.measure == "one_alternative") & (c.branch_condition == "every branch") & (c.branch_min_reads == a.branch_min_reads)]
ys = sorted(e.branch_min_share.unique())
for y, colour in zip(ys, RAMP[-len(ys):] if len(ys) <= len(RAMP) else RAMP * 2):
    v = e[np.isclose(e.branch_min_share, y)].groupby("share_at_least_pct").sites.sum()
    vals = v.to_numpy().astype(float)
    ax.plot(v.index, np.where(vals > 0, vals, np.nan), color=colour, lw=1.6, label=f"every branch at least {100 * y:g}%")
ax.set_yscale("log")
mark_cutoffs(ax)
ax.set_xlabel("Cutoff: share of all reads at least (%)")
ax.set_ylabel("Sites at or above the cutoff")
ax.set_title(f"all kinds, with the branches asked ({a.branch_min_reads} reads or more in every branch)", fontsize=8.5, color=MUTED, loc="left", pad=12)
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
grid(ax)
fig.suptitle("How many sites each cutoff would change (central setting; log scale)", fontsize=10.5, color=INK, x=0.02, ha="left", y=1.0)
fig.subplots_adjust(left=0.06, right=0.99, top=0.84, bottom=0.14, wspace=0.24)
fig.savefig(a.cutoffs_figure)
plt.close(fig)

# --------------------------------------------------------------------------------------- bands
bt = BT[(BT.group == GROUP) & (BT.measure == "one_alternative")]
bands = [x for x in dict.fromkeys(BT.band_pct) if int(bt.sites[bt.band_pct == x].sum()) > 0]
order = sorted(bands, key=lambda s: float(s.split()[0]))
SAYS = ["every branch agrees", "branches differ", "some branch mixed", "every branch keeps the reference", "no branch judges"]
SAY_COLOUR = dict(zip(SAYS, [BLUE, ORANGE, AQUA, YELLOW, GREY]))
fig, axes = plt.subplots(1, 2, figsize=(13.5, 0.55 * len(order) + 2.2), sharey=True)
ypos = np.arange(len(order))[::-1]
for ax, col, cats, colours, title in ((axes[0], "branches_say", SAYS, SAY_COLOUR, "What the branches say"),
                                      (axes[1], "kind", KINDS, KIND_COLOUR, "Kind of site")):
    left = np.zeros(len(order))
    totals = np.array([bt.sites[bt.band_pct == x].sum() for x in order], dtype=float)
    for cat in cats:
        v = np.array([bt.sites[(bt.band_pct == x) & (bt[col] == cat)].sum() for x in order], dtype=float)
        share = 100 * v / np.maximum(totals, 1)
        ax.barh(ypos, share, left=left, height=0.62, color=colours[cat], edgecolor="white", linewidth=1.2,
                label=KIND_LABEL.get(cat, cat))
        for yy, s_, l_ in zip(ypos, share, left):
            if s_ >= 7:
                ax.text(l_ + s_ / 2, yy, f"{s_:.0f}%", ha="center", va="center", fontsize=7.5, color=INK)
        left += share
    ax.set_xlim(0, 100)
    ax.set_xlabel("Sites of the band (%)")
    ax.set_title(title, fontsize=8.5, color=MUTED, loc="left")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
axes[0].set_yticks(ypos)
axes[0].set_yticklabels([f"{x}%   ({int(t):,} sites)" for x, t in zip(order, [bt.sites[bt.band_pct == x].sum() for x in order])])
axes[0].set_ylabel("Share of the reads that show one alternative")
fig.suptitle("What the sites in each band of share are (central setting)", fontsize=10.5, color=INK, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(a.bands_figure)
plt.close(fig)

# ------------------------------------------------------------------------------ read filters
st = settings.copy()
for col in ("min_mapq", "max_clip_pct", "min_base_quality"):
    st[col] = st[col].astype(int)
num = [c_ for c_ in st.columns if c_.startswith(("positions_", "substitutions_", "indels_", "sites_", "clean_"))]
st[num] = st[num].apply(pd.to_numeric)
cen = st[st.setting == central].iloc[0]
ladders = [("max_clip_pct", "Clipped share of the read at most (%)"), ("min_mapq", "Mapping quality at least"),
           ("min_base_quality", "Base quality at least")]
M = "one_alternative"
LINEAR = 2          # the first rows are percentages on a linear scale, the others counts on a log scale
measures = [
    ("Positions with normal depth (%)", lambda r: 100 * r.positions_depth_normal / r.positions_not_n),
    ("Reads with the alternative, at the clean differences (% of central)",
     lambda r: 100 * r.clean_differences_alt_reads / cen.clean_differences_alt_reads),
    ("Other substitutions, share under 10%", lambda r: r[f"substitutions_{M}_under_10"] - r.clean_differences_listed_under_10),
    ("Substitutions, share 10% to under 90%", lambda r: r[f"substitutions_{M}_10_to_50"] + r[f"substitutions_{M}_50_to_90"]),
    ("Indels, share 10% to under 90%", lambda r: r[f"indels_{M}_10_to_50"] + r[f"indels_{M}_50_to_90"]),
    ("All kinds, share 90% or more", lambda r: r[f"substitutions_{M}_90_or_more"] + r[f"indels_{M}_90_or_more"]),
]
# one scale per row, so that the three cutoffs can be compared; the counts on a log scale, because
# one cutoff changes them by a factor of tens and the others by less than two
fig, axes = plt.subplots(len(measures), len(ladders), figsize=(11.5, 2.05 * len(measures) + 0.8), sharex="col", sharey="row")
values = {}
for j, (key, xlabel) in enumerate(ladders):
    rows = pd.concat([st[st.varied == key], st[st.setting == central]]).sort_values(key)
    for i, (ylabel, fn) in enumerate(measures):
        ax = axes[i, j]
        y = np.array([fn(r) for _, r in rows.iterrows()], dtype=float)
        values.setdefault(i, []).extend(y)
        ax.plot(rows[key], y, "-o", color=BLUE, lw=1.6, ms=4.5, mec="white", mew=0.6, zorder=3)
        ax.plot([cen[key]], [fn(cen)], "o", ms=8, mfc="none", mec=ORANGE, mew=1.6, zorder=4)
        ax.grid(axis="y", which="both", color=LIGHT, lw=0.6)
        ax.set_axisbelow(True)
        if j == 0:
            ax.set_ylabel(ylabel.replace(", ", ",\n").replace(" (% of central)", "\n(% of central)") + ("" if i < LINEAR else "\n(sites, log scale)"), fontsize=8)
        if i == len(measures) - 1:
            ax.set_xlabel(xlabel)
        ticks = sorted(rows[key].unique())
        ax.set_xticks(ticks)
        ax.set_xticklabels(["" if (t == 1 and 0 in ticks) else str(t) for t in ticks])
for i in range(len(measures)):
    v = np.array(values[i])
    if i < LINEAR:
        axes[i, 0].set_ylim(np.floor(v.min() - 1), max(100.0, np.ceil(v.max() + 0.5)))
    else:
        v = v[v > 0]
        lo, hi = v.min() / 1.6, v.max() * 1.6
        steps = (1, 2, 5) if hi / lo > 8 else (1, 1.5, 2, 3, 4, 5, 6, 8)
        ticks = [m * 10 ** e for e in range(0, 9) for m in steps if lo <= m * 10 ** e <= hi]
        axes[i, 0].set_yscale("log")
        axes[i, 0].set_ylim(lo, hi)
        axes[i, 0].yaxis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
        axes[i, 0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{x:,.0f}"))
        axes[i, 0].yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
axes[0, 0].plot([], [], "o", ms=8, mfc="none", mec=ORANGE, mew=1.6, label="central value")
axes[0, 0].legend(fontsize=8, loc="lower right")
fig.suptitle("What each cutoff on reads does to the sites (sites counted by the share of reads that show one alternative;\n"
             "each cutoff is varied with the others at their central value; on the sample of chunks)", fontsize=10.5, color=INK, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(a.filters_figure)
plt.close(fig)

# --------------------------------------------------------------------------------------- runs
r = RT[RT.runs_in_reference > 0].sort_values("run_length")
fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.6))
axes = axes.ravel()
ax = axes[0]
ax.bar(r.run_length, r.runs_in_reference, width=0.8, color=BLUE, linewidth=0)
ax.set_yscale("log")
ax.set_xlabel("Length of the run in the reference (bases; the last class is that length or more)")
ax.set_ylabel("Runs in the chromosomes")
ax.set_title("How many runs of one base there are", fontsize=8.5, color=MUTED, loc="left")
grid(ax)
ax = axes[1]
series = [("50% or more show one other length", r.sites - r.one_alternative_under_50, RAMP[0], "o"),
          ("90% or more show one other length", r.one_alternative_90_to_95 + r.one_alternative_95_to_99 + r.one_alternative_99_or_more, RAMP[2], "s"),
          ("95% or more show one other length", r.one_alternative_95_to_99 + r.one_alternative_99_or_more, RAMP[4], "^"),
          ("90% or more do not show the reference length", r.not_reference_90_or_more, ORANGE, "D")]
for label, v, colour, marker in series:
    y = 100 * v.to_numpy(dtype=float) / r.runs_in_reference.to_numpy(dtype=float)
    ax.plot(r.run_length, y, "-", marker=marker, ms=4.5, color=colour, lw=1.5, mec="white", mew=0.5, label=label)
ax.set_ylim(0, None)
ax.set_xlabel("Length of the run in the reference (bases)")
ax.set_ylabel("Runs of that length (%)")
ax.set_title("Runs at which the reads show another length than the reference", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
grid(ax)
ax = axes[2]
q = r[pd.to_numeric(r.one_longer_normal_depth, errors="coerce").fillna(0) >= 20]
med, p10, p90 = (pd.to_numeric(q[f"one_longer_alternative_pct_{x}"]).to_numpy() for x in ("median", "p10", "p90"))
ax.fill_between(q.run_length, p10, p90, color=RAMP[0], alpha=0.45, lw=0, label="80% of the sites")
ax.plot(q.run_length, med, "-o", ms=4.5, color=BLUE, lw=1.8, mec="white", mew=0.5, label="median site")
for x in a.marked:
    ax.axhline(x, color=MUTED, lw=0.6, ls=(0, (3, 3)))
    ax.text(q.run_length.max() + 0.6, x, f"{x}%", fontsize=7.5, color=MUTED, va="center")
ax.set_ylim(40, 101)
ax.set_xlim(q.run_length.min() - 0.5, q.run_length.max() + 0.5)
ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(1))
ax.set_xlabel("Length of the run in the reference (bases)")
ax.set_ylabel("Reads that show the longer run (%)")
ax.set_title("Where most reads show a run one base longer: how far the reads agree", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8, loc="lower left")
grid(ax)
ax = axes[3]
two = pd.read_csv(a.sites, sep="\t", usecols=["group", "kind", "not_reference_pct", "one_alternative_pct"])
two = two[(two.group == GROUP) & (two.kind == "run of one base")]
blues = matplotlib.colors.LinearSegmentedColormap.from_list("blues", ["#eaf3fd"] + RAMP)
h = ax.hist2d(two.not_reference_pct, two.one_alternative_pct, bins=[np.arange(0, 102, 2)] * 2, cmap=blues,
              norm=matplotlib.colors.LogNorm(vmin=1), cmin=1)
for x in a.marked:
    ax.axvline(x, color=MUTED, lw=0.6, ls=(0, (3, 3)))
    ax.axhline(x, color=MUTED, lw=0.6, ls=(0, (3, 3)))
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.set_aspect("equal")
ax.set_xlabel("Reads that do not show the reference length (%)")
ax.set_ylabel("Reads that show one other length (%)")
ax.set_title("The two shares against each other (every listed run)", fontsize=8.5, color=MUTED, loc="left")
fig.colorbar(h[3], ax=ax, shrink=0.85, pad=0.02).set_label("Sites per 2% by 2% cell", fontsize=8)
fig.suptitle("Length changes in runs of one base (central setting)", fontsize=10.5, color=INK, x=0.02, ha="left", y=0.985)
fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.07, wspace=0.22, hspace=0.42)
fig.savefig(a.runs_figure)
plt.close(fig)

# ------------------------------------------------------------------------------------ branches
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
ax = axes[0]
e = c[(c.measure == "one_alternative") & (c.branch_condition == "every branch") & (c.share_at_least_pct == a.marked[1] if len(a.marked) > 1 else 90)]
ks = sorted(e.branch_min_reads.unique())
base_n = int(c[(c.measure == "one_alternative") & (c.branch_condition == "none") & (c.share_at_least_pct == (a.marked[1] if len(a.marked) > 1 else 90))].sites.sum())
for k, colour in zip(ks, RAMP[-len(ks):]):
    v = e[e.branch_min_reads == k].groupby("branch_min_share").sites.sum()
    ax.plot(100 * v.index, v.to_numpy(), "-o", ms=4.5, color=colour, lw=1.5, mec="white", mew=0.5, label=f"{k} read{'s' if k > 1 else ''} or more in every branch")
ax.axhline(base_n, color=GREY, lw=1.0, ls=(0, (4, 3)))
ax.annotate(f"branches not asked: {base_n:,}", (0.02, base_n), xycoords=("axes fraction", "data"), xytext=(0, 3), textcoords="offset points",
            fontsize=8, color=MUTED)
ax.set_ylim(0, base_n * 1.12)
ax.set_xlabel("Share of the alternative that every branch must reach (%)")
ax.set_ylabel("Sites that pass")
ax.set_title(f"Sites at {a.marked[1] if len(a.marked) > 1 else 90}% or more of all reads: asking every branch too", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
grid(ax)

S = pd.read_csv(a.sites, sep="\t", usecols=["group", "kind", "pattern", "branches_say", "branches_A", "branches_low", "not_reference_pct"],
                keep_default_na=False)
D = S[(S.group == GROUP) & (S.branches_say == "branches differ") & (S.branches_low == 0)]
nb = len(D.pattern.iloc[0]) if len(D) else 16
ax = axes[1]
xs = np.arange(1, nb)
sub = D[D.kind == "substitution"].groupby("branches_A").size().reindex(xs, fill_value=0).to_numpy()
ind = D[D.kind != "substitution"].groupby("branches_A").size().reindex(xs, fill_value=0).to_numpy()
ax.bar(xs, sub, width=0.72, color=BLUE, edgecolor="white", linewidth=1.0, label="substitutions")
ax.bar(xs, ind, width=0.72, bottom=sub, color=ORANGE, edgecolor="white", linewidth=1.0, label="insertions and deletions")
ax.set_xticks(xs)
ax.set_xlabel(f"Branches that show the alternative (of {nb})")
ax.set_ylabel("Sites")
ax.set_title(f"The {len(D):,} sites where the branches differ", fontsize=8.5, color=MUTED, loc="left")
ax.legend(fontsize=8)
grid(ax)

ax = axes[2]
bins = np.arange(0, 101, 2)
ax.hist(D.not_reference_pct[D.kind == "substitution"], bins=bins, color=BLUE, linewidth=0, label="substitutions")
ax.hist(D.not_reference_pct[D.kind != "substitution"], bins=bins, histtype="step", color=ORANGE, lw=1.3, label="insertions and deletions")
mark_cutoffs(ax)
ax.set_xlabel("Share of all reads that do not show the reference (%)")
ax.set_ylabel("Sites per 2% of share")
ax.set_title("The same sites by their share in all reads", fontsize=8.5, color=MUTED, loc="left", pad=14)
ax.legend(fontsize=8)
grid(ax)
fig.suptitle("The branches, one by one (central setting)", fontsize=10.5, color=INK, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(a.branches_figure)
plt.close(fig)
