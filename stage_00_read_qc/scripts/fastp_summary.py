#!/usr/bin/env python
"""Summarise the fastp reports: one row per unit (library on one run), a table per run, and a figure.

Run by stage_00_read_qc/Snakefile (rule fastp_summary). By hand, from the repository root:
  python stage_00_read_qc/scripts/fastp_summary.py config/libraries.tsv results/stage_00_read_qc/trimmed_stats.tsv \
      stage_00_read_qc/report_files results/stage_00_read_qc/fastp/*.fastp.json

Arguments: the library table, the `seqkit stats -T` table of the trimmed files, the output folder, then
the fastp JSON reports. The script stops with an error if the reads or bases in any trimmed file differ
from what fastp reported writing, or if any raw file's read count differs from the library table.

Writes, in the output folder:
  fastp_summary.tsv         one row per unit
  fastp_summary_by_run.tsv  median and range of the main numbers for each sequencing run
  fastp_summary.png         the main numbers for every unit, by sequencing run
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

libs_file, stats_file, out_dir, files = sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4:]
out_dir.mkdir(parents=True, exist_ok=True)
N_LABELS = 3      # units named in each panel of the figure

libs = pd.read_csv(libs_file, sep="\t", keep_default_na=False, dtype=str)
libs["unit"] = libs["library"] + "." + libs["run"]
expected = dict(zip(libs["unit"], libs["read_pairs"].astype(int)))

# what is really in the trimmed files, counted by seqkit
stats = pd.read_csv(stats_file, sep="	")
stats["name"] = stats["file"].map(lambda f: Path(f).name.replace(".fastq.gz", ""))
stats = stats.set_index("name")

rows = []
for f in sorted(files):
    j = json.load(open(f))
    unit = Path(f).name.replace(".fastp.json", "")
    before, after = j["summary"]["before_filtering"], j["summary"]["after_filtering"]
    filt, cut = j["filtering_result"], j.get("adapter_cutting", {})
    reads_in = before["total_reads"]
    # fastp looks for an overlap between the two reads in a sample of the pairs. Pairs with an overlap
    # (insert shorter than about 272 bases for reads of 151) are in the histogram, the rest are "unknown".
    ins = j.get("insert_size", {})
    overlapping, not_overlapping = sum(ins.get("histogram", [])), ins.get("unknown", 0)
    rows.append(dict(
        unit=unit, library=unit.split(".")[0], run=unit.split(".")[1],
        fastp_version=j["summary"].get("fastp_version", ""),
        pairs_expected=expected.get(unit, -1),
        pairs_in=reads_in // 2,
        pairs_out=after["total_reads"] // 2,
        pairs_removed_pct=100 * (1 - after["total_reads"] / reads_in),
        reads_failed_low_quality=filt["low_quality_reads"],
        reads_failed_too_many_N=filt["too_many_N_reads"],
        reads_failed_too_short=filt["too_short_reads"],
        reads_adapter_trimmed=cut.get("adapter_trimmed_reads", 0),
        reads_adapter_trimmed_pct=100 * cut.get("adapter_trimmed_reads", 0) / reads_in,
        bases_in=before["total_bases"],
        bases_out=after["total_bases"],
        bases_removed_pct=100 * (1 - after["total_bases"] / before["total_bases"]),
        file_reads_r1=int(stats.loc[f"{unit}_R1", "num_seqs"]),
        file_reads_r2=int(stats.loc[f"{unit}_R2", "num_seqs"]),
        file_bases=int(stats.loc[f"{unit}_R1", "sum_len"] + stats.loc[f"{unit}_R2", "sum_len"]),
        shortest_read_out=int(min(stats.loc[f"{unit}_R1", "min_len"], stats.loc[f"{unit}_R2", "min_len"])),
        bases_adapter_trimmed=cut.get("adapter_trimmed_bases", 0),
        mean_length_out_r1=after.get("read1_mean_length", ""),
        mean_length_out_r2=after.get("read2_mean_length", ""),
        q30_pct_in=100 * before["q30_rate"],
        q30_pct_out=100 * after["q30_rate"],
        gc_pct_out=100 * after["gc_content"],
        duplication_pct=100 * j["duplication"]["rate"],
        pairs_checked_for_overlap=overlapping + not_overlapping,
        pairs_overlapping_pct=100 * overlapping / max(1, overlapping + not_overlapping),
    ))
t = pd.DataFrame(rows)
t.to_csv(out_dir / "fastp_summary.tsv", sep="\t", index=False, float_format="%.6g")

cols = ["pairs_removed_pct", "reads_adapter_trimmed_pct", "bases_removed_pct", "q30_pct_in", "q30_pct_out",
        "duplication_pct", "pairs_overlapping_pct"]
by_run = t.groupby("run").agg(units=("unit", "size"), pairs_in=("pairs_in", "sum"), pairs_out=("pairs_out", "sum"),
                              **{f"{c}_{s}": (c, s) for c in cols for s in ("min", "median", "max")})
by_run.to_csv(out_dir / "fastp_summary_by_run.tsv", sep="\t", float_format="%.6g")

# ---------------------------------------------------------------- figure: every unit, by run
INK, INK2, GRID, AXIS, BLUE = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#257de0"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8})
panels = [("pairs_removed_pct", "Read pairs removed (%)"),
          ("reads_adapter_trimmed_pct", "Reads with adapter removed (%)"),
          ("pairs_overlapping_pct", "Pairs whose two reads overlap (%)")]
runs = sorted(t["run"].unique())
rng = np.random.default_rng(1)
fig, axes = plt.subplots(1, len(panels), figsize=(10.5, 4.0), dpi=150)
for ax, (col, label) in zip(axes, panels):
    xs = t["run"].map({r: i for i, r in enumerate(runs)}) + rng.uniform(-0.22, 0.22, len(t))
    ax.scatter(xs, t[col], s=22, color=BLUE, edgecolor="#ffffff", linewidth=0.8, zorder=3)
    for i, r in enumerate(runs):
        m = t.loc[t["run"] == r, col].median()
        ax.plot([i - 0.32, i + 0.32], [m, m], color=INK, lw=1.4, zorder=4)
    top = t.nlargest(N_LABELS, col)
    ax.text(0, 1.01, "highest: " + ", ".join(top["unit"]), transform=ax.transAxes, va="bottom", ha="left",
            fontsize=7, color=INK2).set_in_layout(False)
    ax.set_xticks(range(len(runs)), runs)
    ax.set_xlabel("Sequencing run")
    ax.set_xlim(-0.6, len(runs) - 0.25)
    ax.set_ylim(0, None)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", length=0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(label, loc="left", fontsize=9.5, color=INK, pad=16)
fig.suptitle(f"fastp on {len(t)} units (one library on one run). Each dot is a unit; the bar is the median of the run",
             x=0.01, ha="left", fontsize=10, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(out_dir / "fastp_summary.png")

bad_files = t[(t["file_reads_r1"] != t["pairs_out"]) | (t["file_reads_r2"] != t["pairs_out"]) | (t["file_bases"] != t["bases_out"])]
mismatch = t[t["pairs_in"] != t["pairs_expected"]]
print(f"units: {len(t)}; pairs in {t['pairs_in'].sum():,}; pairs out {t['pairs_out'].sum():,} "
      f"({100 * t['pairs_out'].sum() / t['pairs_in'].sum():.3f}%)")
print(f"units whose read count differs from the library table: {len(mismatch)}"
      + ("" if mismatch.empty else " (" + ", ".join(mismatch["unit"]) + ")"))
print(f"units whose trimmed files differ from the fastp report in reads or bases: {len(bad_files)}"
      + ("" if bad_files.empty else " (" + ", ".join(bad_files["unit"]) + ")"))
if len(mismatch) or len(bad_files):
    sys.exit(1)
