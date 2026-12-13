#!/usr/bin/env python
"""Summarise the Mash identity check: one table per library, the distance matrix, and two figures.

Run by stage_00_read_qc/Snakefile (rule mash_report). By hand, from the repository root:
  python stage_00_read_qc/scripts/mash_report.py config/libraries.tsv notes/mm_short_read_files.tsv \
      results/stage_00_read_qc/mash/distances.tsv results/stage_00_read_qc/logs/mash stage_00_read_qc/report_files \
      1089129117

Arguments:
  1  library table (one row per library per run)
  2  table of the raw FASTQ files with their read counts, GC content and base quality
  3  distances.tsv from `mash dist` (all sketches against all sketches)
  4  folder with the log of each `mash sketch` run (<library>.log)
  5  output folder
  6  length of the two haplotypes together, in bp (genome_bp in config.yaml)

Writes, in the output folder:
  mash_library_summary.tsv   one row per library
  mash_distance_matrix.tsv   library x library Mash distances
  mash_shared_matrix.tsv     library x library shared hashes (of the sketch size)
  mash_distance_heatmap.png  the matrix as a picture, libraries in branch order
  mash_distance_vs_depth.png each library's median distance to the others against its depth
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

N_LABELS = 4                         # libraries named in the scatter plot

libs_file, manifest_file, dist_file = sys.argv[1], sys.argv[2], sys.argv[3]
log_dir, out_dir = Path(sys.argv[4]), Path(sys.argv[5])
GENOME = int(sys.argv[6])            # both nuclear haplotypes, bp
out_dir.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- libraries
units = pd.read_csv(libs_file, sep="\t", keep_default_na=False, dtype=str)
units["read_pairs"] = units["read_pairs"].astype(int)

# bases, GC content and share of bases at Q30 or above, from the per-file table of the raw reads
files = pd.read_csv(manifest_file, sep="\t", keep_default_na=False).set_index("file")
long = pd.concat([units[["library", "r1"]].rename(columns={"r1": "file"}),
                  units[["library", "r2"]].rename(columns={"r2": "file"})])
long = long.join(files[["bases", "Q30_pct", "GC_pct"]], on="file")
if long["bases"].isna().any():
    sys.exit("some FASTQ files of the library table are not in the file table: "
             + ", ".join(long.loc[long["bases"].isna(), "file"]))
long["gc_bases"] = long["GC_pct"] * long["bases"]
long["q30_bases"] = long["Q30_pct"] * long["bases"]
per_lib = long.groupby("library")[["bases", "gc_bases", "q30_bases"]].sum()

lib = units.groupby("library").agg(
    branch=("branch", "first"), stem=("stem", "first"), sample=("sample", "first"),
    runs=("run", lambda s: "+".join(sorted(s))), read_pairs=("read_pairs", "sum")).reset_index()
lib["bases_gbp"] = lib["library"].map(per_lib["bases"]) / 1e9
lib["depth_per_haplotype"] = lib["library"].map(per_lib["bases"]) / GENOME
lib["gc_pct"] = lib["library"].map(per_lib["gc_bases"] / per_lib["bases"])
lib["q30_pct"] = lib["library"].map(per_lib["q30_bases"] / per_lib["bases"])
lib = lib.sort_values(["branch", "sample"]).reset_index(drop=True)
order = list(lib["library"])

# what Mash itself estimated from the k-mers of each library (printed to its log)
est = {}
for name in order:
    text = (log_dir / f"{name}.log").read_text()
    size = re.search(r"Estimated genome size:\s*(\S+)", text)
    cov = re.search(r"Estimated coverage:\s*(\S+)", text)
    est[name] = (float(size.group(1)) if size else np.nan, float(cov.group(1)) if cov else np.nan)
lib["mash_genome_size_mbp"] = [est[n][0] / 1e6 for n in order]
lib["mash_kmer_coverage"] = [est[n][1] for n in order]

# ---------------------------------------------------------------- distances
d = pd.read_csv(dist_file, sep="\t", keep_default_na=False)
d["shared"] = d["shared_hashes"].str.split("/").str[0].astype(int)
sketch = int(d["shared_hashes"].iloc[0].split("/")[1])
dist = d.pivot(index="a", columns="b", values="distance")
shared = d.pivot(index="a", columns="b", values="shared")
others = [c for c in dist.columns if c not in order]          # sketches of the assembly

D = dist.loc[order, order]
S = shared.loc[order, order]
D.to_csv(out_dir / "mash_distance_matrix.tsv", sep="\t", float_format="%.8f")     # all the digits Mash gives
S.to_csv(out_dir / "mash_shared_matrix.tsv", sep="\t")

off = D.values.copy()
np.fill_diagonal(off, np.nan)
lib["median_distance_to_others"] = np.nanmedian(off, axis=1)
lib["min_distance_to_others"] = np.nanmin(off, axis=1)
lib["max_distance_to_others"] = np.nanmax(off, axis=1)
lib["nearest_library"] = [order[i] for i in np.nanargmin(off, axis=1)]
lib["furthest_library"] = [order[i] for i in np.nanargmax(off, axis=1)]
for o in others:
    lib[f"distance_to_{o}"] = [dist.loc[n, o] for n in order]
    lib[f"shared_with_{o}"] = [shared.loc[n, o] for n in order]

# How far is each library from what its depth predicts? Straight line of log(distance) on depth,
# fitted twice: the second time without the N_LABELS libraries furthest above the first line.
x, y = lib["depth_per_haplotype"].values, np.log(lib["median_distance_to_others"].values)
slope, intercept = np.polyfit(x, y, 1)
keep = np.argsort(y - (intercept + slope * x))[:-N_LABELS]
slope, intercept = np.polyfit(x[keep], y[keep], 1)
lib["distance_over_depth_trend"] = np.exp(y - (intercept + slope * x))   # 1 = on the trend
lib.to_csv(out_dir / "mash_library_summary.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- figures
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
        "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]   # one hue, light to dark
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8})

# 1. heatmap of library x library distance, libraries in branch order
fig, ax = plt.subplots(figsize=(9.6, 8.6), dpi=150)
cmap = LinearSegmentedColormap.from_list("blue", BLUE)
cmap.set_bad("#ffffff")
M = np.ma.masked_invalid(off)
im = ax.imshow(M, cmap=cmap, vmin=np.nanmin(off), vmax=np.nanmax(off), interpolation="nearest")
ax.set_xticks(range(len(order)), order, rotation=90, fontsize=6)
ax.set_yticks(range(len(order)), order, fontsize=6)
for i in range(3, len(order), 3):                              # white rule between branches
    ax.axhline(i - 0.5, color="#ffffff", lw=1.5)
    ax.axvline(i - 0.5, color="#ffffff", lw=1.5)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
cb.set_label("Mash distance (darker = less alike)")
cb.outline.set_visible(False)
ax.set_title(f"Mash distance between the {len(order)} libraries (k = 21, {sketch:,} hashes, k-mers seen at least twice)",
             loc="left", fontsize=10, color=INK)
fig.tight_layout()
fig.savefig(out_dir / "mash_distance_heatmap.png")
plt.close(fig)

# 2. median distance to the other libraries against depth, the two sequencing batches told apart
fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=150)
batches = sorted(lib["runs"].unique())
colors = ["#257de0", "#f47230", "#00b894"]
markers = ["o", "s", "^"]
xs = np.linspace(x.min(), x.max(), 100)
ax.plot(xs, np.exp(intercept + slope * xs), color=AXIS, lw=1.2, zorder=2, label="trend with depth")
for b, c, mk in zip(batches, colors, markers):
    g = lib[lib["runs"] == b]
    ax.scatter(g["depth_per_haplotype"], g["median_distance_to_others"], s=42, color=c, marker=mk,
               edgecolor="#ffffff", linewidth=1.2, label=f"runs {b.replace('+', ' and ')}", zorder=3)
for i in lib["distance_over_depth_trend"].nlargest(N_LABELS).index:      # the libraries furthest above the trend
    ax.annotate(lib.loc[i, "library"], (lib.loc[i, "depth_per_haplotype"], lib.loc[i, "median_distance_to_others"]),
                xytext=(6, 4), textcoords="offset points", fontsize=8, color=INK)
ax.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.set_xlabel("Raw depth per haplotype (×)")
ax.set_ylabel("Median Mash distance to the other libraries")
ax.set_title("Each library's median Mash distance to the other libraries, against its depth",
             loc="left", fontsize=10, color=INK)
ax.legend(frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig(out_dir / "mash_distance_vs_depth.png")
plt.close(fig)

print(f"libraries: {len(order)}; assembly sketches: {', '.join(others)}")
print(f"between libraries: distance min {np.nanmin(off):.5f}, median {np.nanmedian(off):.5f}, max {np.nanmax(off):.5f}")
