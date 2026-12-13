#!/usr/bin/env python
"""Summarise the fastp reports: one row per unit (library on one run), a table per run, and a figure.

Run by stage_00_read_qc/Snakefile (rule fastp_summary). By hand, from the repository root:
  python stage_00_read_qc/scripts/fastp_summary.py config/libraries.tsv results/stage_00_read_qc/trimmed_stats.tsv \
      stage_00_read_qc/report_files 1089129117 results/stage_00_read_qc/fastp/*.fastp.json

Arguments: the library table, the `seqkit stats -T` table of the trimmed files, the output folder, the
length of the two haplotypes together in bp (genome_bp in config.yaml), then the fastp JSON reports.
The script stops with an error if the reads or bases in any trimmed file differ from what fastp
reported writing, or if any raw file's read count differs from the library table.

Writes, in the output folder:
  fastp_summary.tsv         one row per unit
  fastp_summary_by_run.tsv  median and range of the main numbers for each sequencing run
  fastp_summary.txt         the numbers quoted in README.md that are not in the two tables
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

libs_file, stats_file, out_dir, genome_bp, files = sys.argv[1], sys.argv[2], Path(sys.argv[3]), int(sys.argv[4]), sys.argv[5:]
out_dir.mkdir(parents=True, exist_ok=True)
N_LABELS = 3      # units named in each panel of the figure
ADAPTER = "AGATCGGAAGAGC"      # start of the Illumina adapter

libs = pd.read_csv(libs_file, sep="\t", keep_default_na=False, dtype=str)
libs["unit"] = libs["library"] + "." + libs["run"]
expected = dict(zip(libs["unit"], libs["read_pairs"].astype(int)))
branch_of = dict(zip(libs["unit"], libs["branch"]))

# what is really in the trimmed files, counted by seqkit
stats = pd.read_csv(stats_file, sep="\t")
stats["name"] = stats["file"].map(lambda f: Path(f).name.replace(".fastq.gz", ""))
stats = stats.set_index("name")

rows = []
pieces_listed = pieces_other = pieces_unexpected = 0      # adapter pieces removed, by what fastp says of their sequence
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
    for read in ("read1_adapter_counts", "read2_adapter_counts"):
        for seq, n in cut.get(read, {}).items():
            if seq == "others":
                pieces_other += n
            else:
                pieces_listed += n
                if not (seq.startswith(ADAPTER) or ADAPTER.startswith(seq)):
                    pieces_unexpected += n
    rows.append(dict(
        unit=unit, library=unit.split(".")[0], run=unit.split(".")[1], branch=branch_of.get(unit, ""),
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
        # from the trimmed files; fastp's own report gives the mean length as a whole number
        mean_length_out_r1=stats.loc[f"{unit}_R1", "sum_len"] / stats.loc[f"{unit}_R1", "num_seqs"],
        mean_length_out_r2=stats.loc[f"{unit}_R2", "sum_len"] / stats.loc[f"{unit}_R2", "num_seqs"],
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

# ---------------------------------------------------------------- the numbers quoted in the report
L = []
say = L.append
reads_in = 2 * t["pairs_in"].sum()
say("fastp: summary")
say("==============")
say(f"units {len(t)}; read pairs in {t['pairs_in'].sum():,}; kept {t['pairs_out'].sum():,} "
    f"({100 * t['pairs_out'].sum() / t['pairs_in'].sum():.3f}%); removed {t['pairs_in'].sum() - t['pairs_out'].sum():,} "
    f"({100 * (1 - t['pairs_out'].sum() / t['pairs_in'].sum()):.3f}%)")
say("reads that failed fastp's filter (fastp counts reads, and both reads of a pair are removed together):")
for col, label in [("reads_failed_low_quality", "low quality"), ("reads_failed_too_many_N", "too many N"),
                   ("reads_failed_too_short", "too short")]:
    say(f"  {label}: {t[col].sum():,} reads ({100 * t[col].sum() / reads_in:.3f}% of reads)")
say(f"reads with adapter removed: {t['reads_adapter_trimmed'].sum():,} ({100 * t['reads_adapter_trimmed'].sum() / reads_in:.2f}%)")
say(f"bases kept: {100 * t['bases_out'].sum() / t['bases_in'].sum():.3f}%; removed {100 * (1 - t['bases_out'].sum() / t['bases_in'].sum()):.3f}%; "
    f"removed as adapter {100 * t['bases_adapter_trimmed'].sum() / t['bases_in'].sum():.3f}%")
mean_len = pd.concat([t["mean_length_out_r1"], t["mean_length_out_r2"]])
unit_len = t["bases_out"] / (2 * t["pairs_out"])
say(f"mean read length after trimming, by unit: {unit_len.min():.2f} to {unit_len.max():.2f} "
    f"(by file: {mean_len.min():.2f} to {mean_len.max():.2f}); shortest read kept: {t['shortest_read_out'].min()}")
say("")
say(f"Depth per haplotype by branch (bases / {genome_bp:,} bp), before and after trimming")
b = t.groupby("branch")[["bases_in", "bases_out"]].sum() / genome_bp
for name, r in b.iterrows():
    say(f"  {name}: {r.bases_in:.2f} -> {r.bases_out:.2f} (lost {r.bases_in - r.bases_out:.3f})")
lost = b.bases_in - b.bases_out
say(f"  after trimming: lowest {b.bases_out.idxmin()} {b.bases_out.min():.1f}, highest {b.bases_out.idxmax()} {b.bases_out.max():.1f}; "
    f"largest loss {lost.idxmax()} {lost.max():.3f}")
say("")
say(f"Over the {len(t)} units")
say(f"  correlation of the share of pairs removed with the share of bases at Q30 or above (before trimming): "
    f"{np.corrcoef(t['pairs_removed_pct'], t['q30_pct_in'])[0, 1]:+.2f}")
say("The two runs of each library")
for col, label in [("reads_adapter_trimmed_pct", "reads with adapter (%)"), ("pairs_overlapping_pct", "pairs overlapping (%)"),
                   ("duplication_pct", "duplication (%)"), ("gc_pct_out", "GC content (%)")]:
    two = t.sort_values("run").groupby("library")[col].agg(["first", "last", "size"])
    two = two[two["size"] == 2]
    say(f"  {label}: correlation {np.corrcoef(two['first'], two['last'])[0, 1]:.4f} over {len(two)} libraries; "
        f"mean absolute difference {(two['first'] - two['last']).abs().mean():.3f} points")
say("")
say("Adapter pieces removed")
say(f"  fastp lists the sequence of {pieces_listed:,} of {pieces_listed + pieces_other:,} "
    f"({100 * pieces_listed / max(1, pieces_listed + pieces_other):.1f}%); the rest are under 'others'")
say(f"  listed pieces that are not the start of the Illumina adapter {ADAPTER}: {pieces_unexpected:,}")
(out_dir / "fastp_summary.txt").write_text("\n".join(L) + "\n")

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
