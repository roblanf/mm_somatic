#!/usr/bin/env python
"""The neighbour-joining tree of Mash distances: a picture, and which branches and stems form a group in it.

Run by stage_00_read_qc/Snakefile (rule mash_tree_groups). By hand, from the repository root:
  python stage_00_read_qc/scripts/mash_tree_groups.py stage_00_read_qc/report_files/mash_tree.nwk \
      stage_00_read_qc/report_files/mash_library_summary.tsv stage_00_read_qc/report_files/mash_tree.png

Arguments: the tree (Newick), mash_library_summary.tsv, the picture to write. The text report goes to
standard output. The tree is unrooted, so a "group" is one side of an internal branch.
"""
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

text = re.sub(r"\s+", "", open(sys.argv[1]).read())
summ = pd.read_csv(sys.argv[2], sep="\t", keep_default_na=False)
png = sys.argv[3]
branch = dict(zip(summ["library"], summ["branch"]))
stem = dict(zip(summ["library"], summ["stem"].astype(str)))
runs = dict(zip(summ["library"], summ["runs"]))
depth = dict(zip(summ["library"], summ["depth_per_haplotype"].astype(float)))

pos = 0


def parse():
    """One node of the tree: dict(name, length of the branch above it, children, tips below it)."""
    global pos
    node = dict(name=None, children=[])
    if text[pos] == "(":
        pos += 1
        while True:
            node["children"].append(parse())
            if text[pos] == ",":
                pos += 1
            else:
                break
        assert text[pos] == ")"
        pos += 1
        node["tips"] = frozenset().union(*(c["tips"] for c in node["children"]))
    else:
        m = re.match(r"[^:,()]+", text[pos:])
        node["name"] = m.group(0)
        node["tips"] = frozenset([node["name"]])
        pos += m.end()
    m = re.match(r":([0-9.eE+-]+)", text[pos:])
    node["length"] = float(m.group(1)) if m else 0.0
    if m:
        pos += m.end()
    return node


def walk(node):
    yield node
    for c in node["children"]:
        yield from walk(c)


root = parse()
tips = root["tips"]
missing = sorted(tips ^ set(branch))
if missing:
    sys.exit("tips of the tree and libraries of the summary table differ: " + ", ".join(missing))
clades = [(n["tips"], n["length"]) for n in walk(root) if n is not root]
splits = {}
for s, l in clades:
    for side in (s, tips - s):
        splits[side] = max(l, splits.get(side, 0.0))

# ---------------------------------------------------------------- text report
inner = sorted(l for s, l in clades if 1 < len(s) < len(tips) - 1)
term = {next(iter(s)): l for s, l in clades if len(s) == 1}
tl = sorted(term.values())
print(f"tips {len(tips)}; tip branch lengths {tl[0]:.5f} to {tl[-1]:.5f} (median {tl[len(tl)//2]:.5f}); "
      f"internal branch lengths {inner[0]:.5f} to {inner[-1]:.5f} (median {inner[len(inner)//2]:.5f})")
print("longest tip branches: " + ", ".join(f"{k} {v:.5f}" for k, v in sorted(term.items(), key=lambda kv: -kv[1])[:8]))

print("\nBranches whose three leaves form a group of their own:")
for b in sorted(set(branch.values())):
    g = frozenset(l for l in tips if branch[l] == b)
    pairs = [sorted(s) for s in splits if len(s) == 2 and s < g]
    print(f"  {b} (stem {stem[next(iter(g))]:>2}): {'YES, internal branch %.5f' % splits[g] if g in splits else 'no'}"
          + (f"; two of its leaves pair up: {' '.join(pairs[0])}" if g not in splits and pairs else ""))

print("\nStems with two branches: do the six leaves form a group of their own?")
for s_ in sorted(set(stem.values()), key=int):
    g = frozenset(l for l in tips if stem[l] == s_)
    bs = sorted({branch[l] for l in g})
    if len(bs) > 1:
        print(f"  stem {s_} ({' and '.join(bs)}): {'YES, internal branch %.5f' % splits[g] if g in splits else 'no'}")

print("\nAll groups of two to six libraries in the tree, longest internal branch first (then the depth of each library):")
for s, l in sorted(((s, l) for s, l in clades if 2 <= len(s) <= 6), key=lambda x_: -x_[1]):
    names = sorted(s)
    print(f"  {l:.5f}  {' '.join(names):<36} depths {' '.join('%.1f' % depth[n] for n in names)}")

# ---------------------------------------------------------------- picture
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8})
row = 0


def place(node, x0):
    """Give every node its x (distance from the root) and y (row)."""
    global row
    node["x"] = x0 + node["length"]
    if node["children"]:
        for c in node["children"]:
            place(c, node["x"])
        node["y"] = (node["children"][0]["y"] + node["children"][-1]["y"]) / 2
    else:
        node["y"] = row
        row += 1


root["length"] = 0.0
place(root, 0.0)
fig, ax = plt.subplots(figsize=(8.4, 9.6), dpi=150)
for n in walk(root):
    if n is not root:
        ax.plot([n["x"] - n["length"], n["x"]], [n["y"], n["y"]], color=INK2, lw=1.0, solid_capstyle="butt", zorder=2)
    if n["children"]:
        ax.plot([n["x"], n["x"]], [n["children"][0]["y"], n["children"][-1]["y"]], color=INK2, lw=1.0, zorder=2)
batches = sorted(set(runs.values()))
colors = ["#257de0", "#f47230", "#00b894"]
markers = ["o", "s", "^"]
leaves = [n for n in walk(root) if not n["children"]]
for b, c, mk in zip(batches, colors, markers):
    g = [n for n in leaves if runs[n["name"]] == b]
    ax.scatter([n["x"] for n in g], [n["y"] for n in g], s=26, color=c, marker=mk, edgecolor="#ffffff",
               linewidth=0.8, zorder=3, label=f"runs {b.replace('+', ' and ')}")
xmax = max(n["x"] for n in leaves)
for n in leaves:
    ax.text(n["x"] + xmax * 0.012, n["y"], f"{n['name']}  (stem {stem[n['name']]})", va="center", ha="left", fontsize=7, color=INK)
ax.set_ylim(len(leaves) - 0.3, -0.7)
ax.set_xlim(-xmax * 0.01, xmax * 1.16)
ax.set_yticks([])
ax.xaxis.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_xlabel("Branch length (Mash distance). The tree has no root; where the drawing starts is arbitrary")
ax.set_title(f"Neighbour-joining tree of the {len(leaves)} libraries from their Mash distances", loc="left", fontsize=10, color=INK)
ax.legend(frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig(png)
