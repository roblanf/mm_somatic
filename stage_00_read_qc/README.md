# Stage 0: Read QC

Status on 12 December 2026: both parts of this stage have been run on all 48 libraries.

## Summary

- **All 48 libraries are the same plant as the assembly.** None is a different species, and none lacks either haplotype.
- **Depth explains almost all of the differences between libraries.** A model with one number per library reproduces the distance between every pair of libraries with R² = 0.996.
- **Some libraries carry DNA that is not in the assembly.** MMQB has the most (about 42 Mbp), then MMSC (23 Mbp) and MMJC (18 Mbp). What it is cannot be told from these data. Microbes on or in the leaves are the likely source.
- **Some of that DNA is shared between leaves.** The three leaves of branch Q share it, and so do branches K and Q, which grow on the same stem and were sequenced in different batches.
- **The tree built from these distances is a star.** It shows depth and foreign DNA, not the history of the branches. Somatic mutations are far too few to move these distances.
- **The assembly is complete as far as these reads can tell.** Only 0.07% of its sampled k-mers are missing from every library, and only 0.05% of the k-mers sampled from the reads are in nearly every library but not in the assembly.
- **Trimming removed very little.** 0.24% of read pairs and 0.57% of bases went, and no branch lost more than 0.15× of depth per haplotype. Every trimmed file was counted again and is complete.
- **The two batches of libraries differ in fragment length.** The two reads of a pair overlap in about 19% of pairs in one batch and 15% in the other. Each branch is entirely in one batch.

## What this stage does

| Part | Target | What | Status |
|---|---|---|---|
| Identity check | `mash` | A Mash sketch of the raw reads of each library, compared with every other library and with the assembly | Run on all libraries, 12 December 2026 |
| Trimming | `trim` | Adapter removal and removal of very poor read pairs with fastp. Nothing else | Run on all libraries, 12 December 2026 |

A *library* is the DNA of one leaf. There are 48: three leaves (A, B, C) from each of 16 branches, on 13 stems. Each library was sequenced on two runs, so there are 96 pairs of FASTQ files (1,032.1 million read pairs, 311.7 Gbp, reads of 151 bases). The table of libraries is `config/libraries.tsv`.

## How to reproduce it

Everything is run from the top folder of the repository.

```bash
# once: the software
mamba env create -f environment.yml
conda activate mm_somatic

# identity check: 59 jobs
snakemake -s stage_00_read_qc/Snakefile --sdm conda --cores 48 mash

# trimming: 99 jobs
snakemake -s stage_00_read_qc/Snakefile --sdm conda --cores 48 trim
```

On our server every command is prefixed with `numactl --cpunodebind=0 --preferred=0` to keep it on one CPU socket.

**`--sdm conda` is needed in every command.** fastp is only in its own environment, and without the flag Snakemake would take the trimmed reads for the output of other software and delete them. The workflow stops with a message if the flag is missing.

**Cores for trimming.** fastp 1.4.0 uses many more cores than its `--thread` setting, because it adds threads for reading and writing gzip: one job with `--thread 8` was seen using 42 cores. `--cores` therefore does not limit it. To limit it, restrict the CPUs that Snakemake itself may use. We ran the `trim` command above as `numactl --physcpubind=48-95 --preferred=0 snakemake ...`, which holds everything to 48 cores.

**Inputs**, all set in `stage_00_read_qc/config.yaml`:

| Input | Where | In the repository? |
|---|---|---|
| Table of libraries and their FASTQ files | `config/libraries.tsv`, made by `config/make_libraries_table.py` | yes |
| Raw reads | the folder named by `reads_dir` | no |
| Read count, GC content and base quality of each raw file | `notes/mm_short_read_files.tsv` | yes |
| Assembly: two haplotypes, chloroplast, mitochondrion | four FASTA files in `raw_data/`, named under `genome` | no |

**With a new genome.** Only the identity check uses the assembly. Set the new files under `genome` in `config.yaml`, set `genome_bp` to the summed length of the two haplotype files, and run the `mash` target again. The trimmed reads do not depend on the assembly and stay as they are. The steps for the whole workflow are in [`stage_01_genome/README.md`](../stage_01_genome/README.md) (*How to re-run with a new genome*).

**Software:** Mash 2.3, QuickTree 2.5, Newick Utilities 1.6, SeqKit 2.14.0, Snakemake 9.27.2 and Python 3.14 with pandas, NumPy and Matplotlib, all pinned in `environment.yml`. fastp 1.4.0 is in its own environment (`stage_00_read_qc/envs/fastp.yaml`), which Snakemake builds on first use because of `--sdm conda`.

**Outputs:** sketches, distances and logs go to `results/stage_00_read_qc/`, which is not tracked by git. The small tables and figures used in this report go to `stage_00_read_qc/report_files/`, which is tracked.

**Time:** sketching the 48 libraries and computing the distances took 8 minutes 13 seconds on 48 cores. Everything after the sketches takes about one minute on 6 cores. Trimming took 31 minutes 19 seconds on 48 cores, two fastp jobs at a time, and counting the trimmed files and making the summary took 2 minutes 42 seconds. The trimmed reads take 225 GB.

**What was run, exactly.** The 48 library sketches were made on 12 December 2026 with the command in the table below, before the workflow was moved into this folder. They were then moved to `results/stage_00_read_qc/mash/reads/`, and every later step was run from this folder with the `mash` command above. To confirm that this folder's sketch rule gives the same result, MMAA was sketched again from the raw reads with it: the new sketch shares 10,000 of 10,000 hashes with the first one (Mash distance 0).

Trimming was started three times on 12 December 2026. The first two starts were stopped within two minutes because fastp was using more cores than our share of the server. Three units finished during the second start and were kept; the third start, held to 48 cores, did the other 93. All 96 reports name fastp 1.4.0 and the same command.

## Identity check: method

| Step | Rule | Command |
|---|---|---|
| Sketch each library (both runs, both reads of each pair) | `mash_sketch_reads` | `zcat <4 FASTQ files> \| mash sketch -r -m 2 -k 21 -s 10000 -I <library> -o <library> -` |
| Sketch each part of the assembly | `mash_sketch_genome_part` | `cat <FASTA> \| mash sketch -k 21 -s 10000 -I <part> -o <part> -` |
| Sketch the whole assembly | `mash_sketch_genome_joined` | `cat <4 FASTA files> \| mash sketch -k 21 -s 10000 -I joined_genome -o joined_genome -` |
| All distances, and the hashes of every sketch | `mash_dist` | `mash paste all <53 sketches>`, `mash dist all.msh all.msh`, `mash info -d all.msh` |
| Tree | `mash_tree` | `mash triangle <48 library sketches>`, then `quicktree -in m -out t`, then `nw_order -c n` |
| Tables and figures | `mash_report`, `mash_hash_analysis`, `mash_tree_groups` | the three scripts of the same names in `scripts/` |

A sketch is the 10,000 smallest hash values of all the 21-base sequences (k-mers) in a data set. Two sketches of the same genome hold nearly the same hashes. Mash turns the share of hashes in common into a distance that is roughly the share of bases that differ.

For reads, `-m 2` counts a k-mer only if the library has it at least twice. This removes most sequencing errors. It also removes real k-mers that a library happened to cover once or not at all, which matters at 4× to 8× per haplotype and is why depth appears in every result below.

**Hash-by-hash comparison.** Mash reports one distance per pair. To see which k-mers differ, `mash_hash_analysis.py` takes the hashes below the smallest "largest hash" of any sketch. Below that value every sketch is complete, so those hashes are the same random sample of k-mers in every data set, and each can be scored present or absent in each library. One such hash stands for about 62,000 distinct k-mers. The assembly has 9,608 of them, so about 598 million distinct 21-mers.

## Identity check: results

### Every library is the same plant as the assembly

| Comparison | Mash distance | Hashes in common, of 10,000 |
|---|---|---|
| A library and the whole assembly | 0.00092 (MMHA) to 0.00403 (MMSC), median 0.00163 | 8,500 to 9,625 |
| Two libraries (1,128 pairs) | 0.00158 to 0.00677, median 0.00327 | 7,661 to 9,367 |
| A library and the decipiens-like haplotype alone | 0.0120 to 0.0143 | 5,875 to 6,359 |
| A library and the virginea-like haplotype alone | 0.0130 to 0.0152 | 5,715 to 6,149 |
| The two haplotypes of the assembly | 0.0395 | 2,788 |

Every library is at least three times closer to the two haplotypes together than to either one alone, so every library contains both. The furthest library is about ten times closer to the assembly than the two haplotypes are to each other. A library of another species would be far outside this range.

No library shares a hash with the chloroplast sketch, and each shares 6 or 7 with the mitochondrion sketch. The organelle genomes are too small to show in a sketch of 10,000 hashes, so this check says nothing about them.

### Depth explains almost all of the rest

![Heatmap of Mash distance between the 48 libraries](report_files/mash_distance_heatmap.png)

Dark rows in the heatmap are libraries that are far from every other library. They are the libraries with the least depth, and MMSC and MMQB, which are darker than their depth explains.

![Median Mash distance of each library to the others, against depth](report_files/mash_distance_vs_depth.png)

- The correlation between a library's depth and its median distance to the other libraries is −0.80. For the number of assembly hashes a library misses, it is −0.94.
- A model that gives each library one number and predicts the distance of a pair as the sum of the two numbers has R² = 0.996. Almost nothing about a pair matters beyond the two libraries in it.
- The two sequencing batches (runs 426 and 427, runs 429 and 435) do not differ: pairs from the same batch are no closer than pairs from different batches (+0.3 and +2.3 hashes against the model).
- The libraries furthest above the trend with depth are MMQB (1.6 times the trend), MMSC (1.4), MMJC (1.3) and MMQC (1.2). They are the four with the most DNA that is not in the assembly.

### The assembly and the reads hold the same k-mers

| The 9,608 sampled k-mers of the assembly | Number | Share |
|---|---|---|
| in all 48 libraries | 3,057 | 31.8% |
| in 37 to 47 libraries | 6,395 | 66.6% |
| in 13 to 36 libraries | 127 | 1.3% |
| in 1 to 12 libraries | 22 | 0.2% |
| in no library | 7 | 0.07% |

| The 4,834 sampled k-mers that are in at least one library and not in the assembly | Number |
|---|---|
| in one library only | 3,916 |
| in 2 or 3 libraries | 535 |
| in 4 to 12 libraries | 329 |
| in 13 to 36 libraries | 49 |
| in 37 to 47 libraries | 5 |
| in all 48 libraries | 0 |

- Seven assembly k-mers (0.07%) are in no library. These are candidates for errors in the assembly, or for sequence that these libraries cover poorly.
- Five k-mers that are not in the assembly are in nearly every library. That is 0.05% of a library's k-mers, or about 0.3 Mbp. So the reads hold very little eucalypt sequence that the assembly lacks.
- Of the assembly's k-mers, 3,568 are in the decipiens-like haplotype only, 3,365 in the virginea-like haplotype only, and 2,671 in both. The other four are in the mitochondrion.

### Some libraries carry DNA that is not in the assembly

In a typical library 1.5% of the sampled k-mers are not in the assembly (136 hashes). Eight libraries stand out:

| Library | Hashes not in the assembly | Share of the library's hashes | Found in this library only | Found only in this branch | Shared with other branches | Beyond a typical library (Mbp) | GC content (%) |
|---|---|---|---|---|---|---|---|
| MMQB | 808 | 8.1% | 438 | 31 | 334 | 42 | 39.55 |
| MMSC | 502 | 5.5% | 422 | 1 | 75 | 23 | 39.30 |
| MMJC | 418 | 4.4% | 351 | 1 | 63 | 18 | 38.88 |
| MMQC | 289 | 3.2% | 147 | 21 | 116 | 10 | 39.21 |
| MMKA | 256 | 2.8% | 89 | 3 | 159 | 7 | 39.09 |
| MMBC | 254 | 2.7% | 88 | 1 | 160 | 7 | 38.78 |
| MMQA | 250 | 2.7% | 62 | 20 | 164 | 7 | 39.19 |
| MMLC | 235 | 2.5% | 81 | 0 | 149 | 6 | 38.89 |

"Shared with other branches" leaves out the few hashes (2 to 5) that nearly every library has. "Beyond a typical library" is the number of hashes above the median library, times 62,000 k-mers per hash. It counts distinct sequence seen at least twice, so it is a lower bound.

- **It is real DNA, not sequencing error.** A k-mer has to be seen twice to count. Seeing 42 Mbp of sequence twice takes at least 1.4% of MMQB's reads if they covered it perfectly evenly, and about 2% or more if they fell at random.
- **It goes with GC content.** Across the 48 libraries the share of k-mers not in the assembly correlates with GC content (+0.54) and not with base quality (−0.08) or depth (+0.16). MMQB has the highest GC content of all the libraries, 39.55% against a median of 38.97%, and MMSC is second highest (39.30%). In those libraries the foreign DNA is richer in G and C than the eucalypt genome. MMJC's GC content is ordinary (38.88%), so its foreign DNA may be of a different kind.
- **What it is cannot be told from these data.** Mash was only asked to compare the libraries with each other and with the assembly. The amount in MMQB is the size of one fungal genome or of several bacterial genomes.
- **The background level is probably sequencing error seen twice.** Among the other libraries the number of k-mers found in one library only is 23 to 89 and rises with depth (correlation +0.51 without the five highest libraries), as repeated errors should. This is an interpretation, not a measurement.

### Leaves of a branch, and branches of a stem

After each library's own number is taken out (the model above), what is left over for a pair shows whether the two libraries are more alike than their depths predict. It is given here in hashes of the 10,000, and negative means more alike.

| Kind of pair | Pairs | Mean (hashes) |
|---|---|---|
| Two leaves of one branch | 48 | −19.9 |
| Two branches of one stem | 27 | −17.7 |
| Different stems, same sequencing batch | 495 | +0.3 |
| Different stems, different batch | 558 | +2.3 |

- **Leaves of a branch are slightly more alike than other pairs.** None of 2,000 random reassignments of libraries to branches gave a mean as low as −19.9 (they gave 0.0 ± 2.9).
- **Most of it is branch Q.** By branch the mean is: A −6, B −17, D −12, E −15, G −16, H −2, J −22, K −21, L −10, N −19, O −21, P −28, Q −113, R −6, S +2, T −12.
- **Branches K and Q, on stem 17, are alike too** (−53). The other two stems with two branches are not: L and R on stem 19 (+5), S and T on stem 23 (−5). Over all 120 pairs of branches the mean is +0.9 with a standard deviation of 9.5.
- **What Q's leaves share is DNA that is not in the assembly.** Of the k-mers that are not in the assembly, 35 are in at least two leaves of Q and in no other library. No other branch has more than 4.
- **K and Q share it as well.** 46 such k-mers are found only in libraries of K and Q, with both branches represented. For the 117 pairs of branches on different stems the median is 2 and the largest is 22.
- **This is not a sequencing artefact.** K was sequenced on runs 426 and 427 and Q on runs 429 and 435. The shared DNA was in the samples. It could be the same microbes living on both branches of stem 17, or the same contamination reaching both sets of samples during DNA extraction. These data cannot tell which.
- **None of this is somatic mutation.** One mutation changes at most 42 k-mers. A thousand mutations private to a branch would change 42,000 k-mers, which is less than one hash.

**Missing pieces.** A large piece of the genome lost in one branch would show as assembly k-mers missing from all three of its leaves but present in nearly all other libraries. The counts per branch are 0 to 11 hashes, and all are in the range given by three libraries of similar depth taken from three different branches, except B (3 against a 95th percentile of 1) and N (4 against 2). One hash is about 62 kb of sequence, so losses below a few hundred kb cannot be seen this way. Depth after mapping is the proper test.

### The tree

![Neighbour-joining tree of the 48 libraries from their Mash distances](report_files/mash_tree.png)

- **The tree is a star.** Tip branches are 0.00079 to 0.00364 long. No internal branch is longer than 0.00011, and the median internal branch is 0.00001.
- **The longest tips are the outliers already seen:** MMSC, MMPB, MMLA and MMQB. Low depth and foreign DNA both lengthen a tip.
- **Three branches form a group of their own:** Q (internal branch 0.00005), J (0.00002) and O (0.00001). The six libraries of stem 17 (K and Q) also form a group (0.00002). The other 13 branches and the other two stems with two branches do not.
- **Libraries of low depth group together** whatever their branch: MMGA, MMHC, MMLA, MMPA, MMPB and MMSC, all between 4.3× and 4.9×, form one group.
- **The tree says nothing about how the branches are related.** Its structure comes from depth and from shared foreign DNA. The Newick file is `report_files/mash_tree.nwk` and the list of groups is `report_files/mash_tree_groups.txt`.

### MMLC

MMLC was flagged before this stage because its two runs differ in size (6.9 and 18.9 million read pairs). As a whole library it looks ordinary here: distance to the assembly 0.00132, and 2.5% of its k-mers not in the assembly. A single run is too shallow for this check, so this check cannot say whether both runs are the same leaf. The trimming results below suggest they are.

### Every library

Depth is raw bases divided by the length of the two haplotypes (1,089 Mbp). The last three columns count the sampled hashes described under Method. The column before them counts all 10,000 hashes of the sketch.

| Library | Branch | Stem | Runs | Depth (×) | GC (%) | Distance to assembly | Hashes shared with assembly (of 10,000) | Assembly hashes missed | Not in assembly (%) | Of those, in this library only |
|---|---|---|---|---|---|---|---|---|---|---|
| MMAA | A | 2 | 429, 435 | 6.4 | 38.97 | 0.00139 | 9,439 | 390 | 1.66 | 61 |
| MMAB | A | 2 | 429, 435 | 6.2 | 38.90 | 0.00131 | 9,473 | 394 | 1.21 | 48 |
| MMAC | A | 2 | 429, 435 | 7.0 | 38.91 | 0.00124 | 9,500 | 274 | 2.22 | 115 |
| MMBA | B | 3 | 426, 427 | 6.3 | 38.64 | 0.00155 | 9,378 | 449 | 1.63 | 61 |
| MMBB | B | 3 | 426, 427 | 7.3 | 38.90 | 0.00114 | 9,536 | 288 | 1.68 | 63 |
| MMBC | B | 3 | 426, 427 | 6.9 | 38.78 | 0.00164 | 9,344 | 396 | 2.68 | 88 |
| MMDA | D | 7 | 429, 435 | 7.1 | 38.90 | 0.00106 | 9,571 | 274 | 1.54 | 57 |
| MMDB | D | 7 | 429, 435 | 6.7 | 38.96 | 0.00116 | 9,529 | 317 | 1.53 | 72 |
| MMDC | D | 7 | 429, 435 | 6.0 | 38.92 | 0.00156 | 9,377 | 473 | 1.44 | 58 |
| MMEA | E | 8 | 429, 435 | 7.6 | 39.01 | 0.00101 | 9,588 | 247 | 1.66 | 56 |
| MMEB | E | 8 | 429, 435 | 5.9 | 38.74 | 0.00163 | 9,347 | 533 | 1.07 | 37 |
| MMEC | E | 8 | 429, 435 | 6.2 | 38.84 | 0.00140 | 9,435 | 451 | 1.05 | 37 |
| MMGA | G | 13 | 426, 427 | 4.7 | 39.03 | 0.00258 | 8,999 | 876 | 1.08 | 50 |
| MMGB | G | 13 | 426, 427 | 5.9 | 38.98 | 0.00156 | 9,376 | 471 | 1.51 | 72 |
| MMGC | G | 13 | 426, 427 | 4.8 | 38.95 | 0.00244 | 9,050 | 819 | 1.07 | 56 |
| MMHA | H | 14 | 429, 435 | 7.6 | 38.85 | 0.00092 | 9,625 | 205 | 1.70 | 80 |
| MMHB | H | 14 | 429, 435 | 5.9 | 38.79 | 0.00144 | 9,421 | 459 | 1.18 | 49 |
| MMHC | H | 14 | 429, 435 | 4.6 | 38.93 | 0.00259 | 8,994 | 918 | 0.69 | 23 |
| MMJA | J | 16 | 429, 435 | 5.7 | 39.07 | 0.00174 | 9,308 | 554 | 1.31 | 51 |
| MMJB | J | 16 | 429, 435 | 5.4 | 39.04 | 0.00183 | 9,272 | 626 | 0.93 | 40 |
| MMJC | J | 16 | 429, 435 | 6.2 | 38.88 | 0.00226 | 9,115 | 468 | 4.37 | 351 |
| MMKA | K | 17 | 426, 427 | 5.6 | 39.09 | 0.00210 | 9,173 | 557 | 2.75 | 89 |
| MMKB | K | 17 | 426, 427 | 6.7 | 38.71 | 0.00134 | 9,461 | 333 | 2.01 | 72 |
| MMKC | K | 17 | 426, 427 | 4.9 | 39.20 | 0.00260 | 8,990 | 805 | 1.99 | 55 |
| MMLA | L | 19 | 426, 427 | 4.5 | 39.05 | 0.00332 | 8,737 | 1,137 | 1.04 | 38 |
| MMLB | L | 19 | 426, 427 | 5.1 | 38.99 | 0.00266 | 8,970 | 862 | 1.60 | 66 |
| MMLC | L | 19 | 426, 427 | 7.2 | 38.89 | 0.00132 | 9,469 | 288 | 2.46 | 81 |
| MMNA | N | 20 | 426, 427 | 7.5 | 39.03 | 0.00098 | 9,602 | 226 | 1.73 | 71 |
| MMNB | N | 20 | 426, 427 | 7.2 | 39.18 | 0.00118 | 9,523 | 333 | 1.39 | 55 |
| MMNC | N | 20 | 426, 427 | 5.7 | 38.73 | 0.00199 | 9,214 | 634 | 1.45 | 62 |
| MMOA | O | 22 | 426, 427 | 5.3 | 39.12 | 0.00211 | 9,171 | 677 | 1.46 | 71 |
| MMOB | O | 22 | 426, 427 | 5.9 | 39.08 | 0.00162 | 9,351 | 500 | 1.45 | 85 |
| MMOC | O | 22 | 426, 427 | 5.6 | 39.07 | 0.00165 | 9,343 | 540 | 1.10 | 45 |
| MMPA | P | 28 | 429, 435 | 4.6 | 38.84 | 0.00285 | 8,902 | 998 | 0.75 | 25 |
| MMPB | P | 28 | 429, 435 | 4.3 | 38.95 | 0.00344 | 8,697 | 1,210 | 0.65 | 23 |
| MMPC | P | 28 | 429, 435 | 6.0 | 38.93 | 0.00139 | 9,441 | 446 | 0.99 | 37 |
| MMQA | Q | 17 | 429, 435 | 5.9 | 39.19 | 0.00208 | 9,180 | 558 | 2.69 | 62 |
| MMQB | Q | 17 | 429, 435 | 6.5 | 39.55 | 0.00309 | 8,818 | 417 | 8.08 | 438 |
| MMQC | Q | 17 | 429, 435 | 5.3 | 39.21 | 0.00271 | 8,951 | 744 | 3.16 | 147 |
| MMRA | R | 19 | 429, 435 | 5.8 | 39.05 | 0.00168 | 9,329 | 541 | 1.21 | 36 |
| MMRB | R | 19 | 429, 435 | 6.2 | 39.09 | 0.00139 | 9,441 | 411 | 1.43 | 53 |
| MMRC | R | 19 | 429, 435 | 6.0 | 39.15 | 0.00159 | 9,366 | 476 | 1.50 | 42 |
| MMSA | S | 23 | 426, 427 | 6.4 | 38.98 | 0.00123 | 9,501 | 355 | 1.43 | 65 |
| MMSB | S | 23 | 426, 427 | 6.4 | 38.86 | 0.00136 | 9,454 | 375 | 1.67 | 60 |
| MMSC | S | 23 | 426, 427 | 4.9 | 39.30 | 0.00403 | 8,500 | 1,014 | 5.52 | 422 |
| MMTA | T | 23 | 426, 427 | 4.9 | 39.05 | 0.00264 | 8,976 | 875 | 1.33 | 58 |
| MMTB | T | 23 | 426, 427 | 5.3 | 38.85 | 0.00221 | 9,131 | 720 | 1.39 | 54 |
| MMTC | T | 23 | 426, 427 | 6.3 | 39.11 | 0.00148 | 9,407 | 425 | 1.65 | 79 |

## Identity check: what it cannot show

- **Which branch a library came from.** All 48 libraries are one plant, so two libraries swapped between branches would look the same as two that were not. The only hint is the foreign DNA shared within branch Q and within stem 17.
- **Eucalypt DNA carried from one library into another.** It has the same genome, so it adds no new k-mers.
- **Anything small.** One hash stands for about 62 kb of sequence. The organelle genomes, and any difference below a few hundred kb, are below what a sketch of 10,000 hashes can show.
- **Whether the two runs of a library are the same leaf.** Each run alone is too shallow. The trimming results below give a first answer.

## Trimming: method

A *unit* is one library on one run, so there are 96. Each unit is one job:

```bash
fastp --in1 <R1> --in2 <R2> --out1 <trimmed R1> --out2 <trimmed R2> \
      --disable_trim_poly_g --thread 8 --json <report.json> --html <report.html> --report_title <unit>
```

- Adapters are removed. There is no quality trimming, no base correction and no removal of duplicates.
- fastp's default filter on whole pairs stays on: a pair is removed if either read has more than 40% of its bases below Q15, has more than 5 Ns, or is shorter than 15 bases after adapter removal.
- Afterwards `seqkit stats` counts the reads and bases in all 192 trimmed files, and `fastp_summary.py` stops with an error if any file differs from what fastp reported writing, or if any raw file's read count differs from the library table.

## Trimming: results

### Very little is removed

| | Number | Share |
|---|---|---|
| Read pairs in | 1,032,138,638 | |
| Read pairs kept | 1,029,680,769 | 99.762% |
| Read pairs removed for low quality | 2,097,178 | 0.203% |
| Read pairs removed for too many Ns | 360,691 | 0.035% |
| Read pairs removed for length | 0 | |
| Reads with adapter removed | 33,073,984 | 1.60% of reads |
| Bases in | 311,705,868,676 | |
| Bases kept | 309,924,348,326 | 99.428% |
| Bases removed as adapter | 1,039,335,716 | 0.333% |

- **Every file is accounted for.** Each raw file held exactly the number of read pairs in the library table. Each trimmed file holds exactly the reads and bases that fastp reported writing.
- **Reads stay full length.** The mean read length after trimming is 150.2 to 150.7 bases by unit, and the shortest read kept is 31 bases.
- **Depth is almost unchanged.** After trimming a branch has 14.8× (branch P) to 20.4× (branch B) per haplotype. No branch lost more than 0.15×.

### By sequencing run

![fastp results for the 96 units, by sequencing run](report_files/fastp_summary.png)

Each cell is the median of the 24 units of the run, with the range in brackets.

| Run | Read pairs removed (%) | Reads with adapter removed (%) | Bases removed (%) | Bases at Q30 or above before trimming (%) | Duplication, fastp's estimate (%) | Pairs whose two reads overlap (%) |
|---|---|---|---|---|---|---|
| 426 | 0.064 (0.056 to 0.092) | 1.58 (1.20 to 2.48) | 0.39 (0.33 to 0.57) | 93.2 (92.3 to 93.9) | 1.11 (0.85 to 1.31) | 18.9 (14.8 to 22.0) |
| 427 | 0.133 (0.119 to 0.190) | 1.60 (1.22 to 2.51) | 0.46 (0.40 to 0.64) | 92.2 (91.3 to 93.0) | 1.01 (0.91 to 1.23) | 19.1 (15.0 to 22.1) |
| 429 | 0.209 (0.192 to 0.248) | 1.39 (1.04 to 2.35) | 0.50 (0.43 to 0.74) | 92.2 (91.7 to 92.6) | 1.55 (1.36 to 1.64) | 14.9 (13.2 to 17.5) |
| 435 | 0.514 (0.496 to 0.556) | 1.39 (1.03 to 2.33) | 0.80 (0.74 to 1.04) | 90.8 (90.2 to 91.3) | 1.51 (1.34 to 1.62) | 14.9 (13.3 to 17.5) |

- **How many pairs are removed depends on the run, not the library.** Across the 96 units the share removed follows base quality (correlation −0.92 with the share of bases at Q30 or above). Run 435 has the lowest quality and loses the most, 0.5%. Nothing comes near the 1% at which we had agreed to look more closely.
- **Adapter and overlap belong to the library.** The two runs of a library give the same share of reads with adapter (correlation 0.999 over the 48 libraries; mean difference 0.014 percentage points) and the same share of overlapping pairs (correlation 1.000; mean difference 0.12 points).
- **The two batches of libraries differ in fragment length.** fastp looks for an overlap between the two reads of a pair, which exists when the fragment is shorter than about 272 bases. In the libraries of runs 426 and 427 about 19% of pairs overlap. In the libraries of runs 429 and 435 about 15% do. So the first batch has shorter fragments. Each branch is entirely in one batch (B, G, K, L, N, O, S, T in the first; A, D, E, H, J, P, Q, R in the second).
- **Duplication is low.** fastp estimates it from the sequences alone at 0.85% to 1.64% by unit, about 1.0% to 1.1% in the first batch and 1.5% in the second. Mapping gives the proper figure.
- **Adapter sequences are the expected ones.** fastp lists the sequence of 46% of the pieces it removed, and every one of those is the start of the Illumina adapter `AGATCGGAAGAGC`. It does not list the rest.

### The two runs of MMLC

The two runs of MMLC differ in size (6.9 and 18.9 million read pairs), which was the reason for the flag. Otherwise they match as closely as the two runs of any other library: 1.600% and 1.604% of reads with adapter, 18.98% and 19.07% of pairs overlapping, and GC content of 38.84% and 38.86%. Across libraries of the same batch those figures range from 1.2% to 2.5% and from 14.8% to 22.1%. So the two runs are almost certainly the same library, sequenced unevenly. Mapping will confirm it.

## What it means for the next stages

1. **No library is dropped**, and all 96 pairs of trimmed files go on to mapping.
2. **Foreign DNA is dealt with at mapping** (stage 1). A foreign read that maps wrongly to a conserved eucalypt gene would appear in two or three leaves of one branch and nowhere else, which is what a real somatic mutation looks like. After the first mapping round the unmapped reads are assembled, the contigs are identified, and they are added to the mapping reference as decoys. No read is classified and removed before mapping.
3. **Depth differs between branches**, from 14.8× to 20.4× per haplotype after trimming, so the power to see a mutation differs between branches. Branch P has the least.
4. **Overlapping reads must be counted once.** In 13% to 22% of pairs the two reads cover some of the same bases. Those bases are one observation of the fragment, not two, so evidence is counted by fragment.
5. **Batch goes with branch.** The two batches differ in fragment length, run quality and duplication, and no branch has libraries in both. Controls made of libraries from different branches are therefore built within a batch.

## Files in this folder

| File | What |
|---|---|
| `Snakefile`, `config.yaml` | The workflow and its settings |
| `envs/fastp.yaml` | The fastp environment |
| `scripts/mash_report.py` | Table per library, distance matrices, heatmap and depth figure |
| `scripts/mash_hash_analysis.py` | Hash-by-hash comparison of the sketches |
| `scripts/mash_tree_groups.py` | Tree figure and the groups in the tree |
| `scripts/fastp_summary.py` | Tables and figure of the fastp reports, and the check that every trimmed file is complete |
| `report_files/mash_library_summary.tsv` | One row per library: depth, GC, Mash's own estimates, distances to the other libraries and to each part of the assembly |
| `report_files/mash_distance_matrix.tsv`, `mash_shared_matrix.tsv` | Distance and number of shared hashes for every pair of libraries |
| `report_files/mash_hash_analysis.txt`, `mash_hash_classes_per_library.tsv` | Full output of the hash-by-hash comparison |
| `report_files/mash_tree.nwk`, `mash_tree.png`, `mash_tree_groups.txt` | The tree, its figure, and its groups |
| `report_files/mash_distance_heatmap.png`, `mash_distance_vs_depth.png` | The two other figures of the identity check |
| `report_files/fastp_summary.tsv` | One row per unit: read pairs in, kept and removed, the reason, adapter, bases, quality, duplication, overlapping pairs, and the counts made from the trimmed files |
| `report_files/fastp_summary_by_run.tsv`, `fastp_summary.png` | The same by sequencing run, and its figure |
| `report_files/fastp_summary.txt` | The other trimming numbers quoted in this report: totals, depth by branch before and after, the correlations, and the adapter sequences |
