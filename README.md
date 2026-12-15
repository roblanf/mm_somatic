# Somatic Mutations in the Meelup Mallee

This repo contains scripts to estimate somatic mutations in the Meelup Mallee genome.

# Setting up

# Raw data

This folder contains the raw data for the project. This consists of the following:

The Meelup mallee diploid genome, sorted into two haplotypes by parental lineage: 

* `E_phylacis_decipiens_like.scaffolds.fa`
* `E_phylacis_virginea_like.scaffolds.fa`
* `E_phylacis.mito.ctg.fasta`
* `E_phylacis.pltd.ctg.fasta`
* `E_phylacis_unassigned_contigs.fa`

Briefly, there are 11 full length chromosomes in each of the nuclear files. The plastid is complete and circular, and high quality. The mitochondrion is in 2 linear and 1 circular fragment and is much less certain. The unassigned contigs are 117 contigs that could not be assigned to either haplotype. Most are copies of sequence already in the haplotypes (see Stage 1).

A full summary and brief QC of these data is provided (by Claude) in `notes/mm_genome_summary.md`

Raw short read sequencing data.

* 16 branches were sampled, from 13 stems of the plant. Stems 17, 19 and 23 each have two branches (K and Q, L and R, S and T).
* Three leaves were taken from the tip of each branch. Each leaf is one sample and one sequencing library, so there are 48 libraries.
* One library was labelled ambiguously and is not used. Its files are named `MMB`, with no letter for the leaf, and it had been taken for the third leaf of branch B (`MMBC` in the table). Read depth after mapping shows that it is not a leaf of branch B (stage 1). That leaves 47 libraries, two of them for branch B.
* The libraries were ordered as PCR-free and were sequenced with Illumina paired reads of 151 bp. Each library was sequenced on two runs.
* In total there are 1,032 million read pairs (312 Gbp).

In the table below a branch is named by its letter, and its three samples are numbered 1 to 3 (leaves A, B and C in the library and file names). Depth is the raw bases divided by 1,089 Mbp, the two haplotypes together, so it is the depth to expect on each haplotype before any filtering. Added over its three samples, a branch has 14.9× (branch P) to 20.4× (branches B and N). Without the library that is not used, branch B has 13.6×.

| Branch | Stem | Sample | Library | Read pairs (millions) | Bases (Gbp) | Depth (×) |
|---|---|---|---|---|---|---|
| A | 2 | 1 | `MMAA` | 23.0 | 6.94 | 6.4 |
| A | 2 | 2 | `MMAB` | 22.4 | 6.78 | 6.2 |
| A | 2 | 3 | `MMAC` | 25.2 | 7.61 | 7.0 |
| B | 3 | 1 | `MMBA` | 22.6 | 6.84 | 6.3 |
| B | 3 | 2 | `MMBB` | 26.3 | 7.93 | 7.3 |
| B | 3 | 3 | `MMBC` (labelled `MMB`, not used) | 24.8 | 7.48 | 6.9 |
| D | 7 | 1 | `MMDA` | 25.6 | 7.74 | 7.1 |
| D | 7 | 2 | `MMDB` | 24.0 | 7.26 | 6.7 |
| D | 7 | 3 | `MMDC` | 21.8 | 6.57 | 6.0 |
| E | 8 | 1 | `MMEA` | 27.4 | 8.26 | 7.6 |
| E | 8 | 2 | `MMEB` | 21.2 | 6.39 | 5.9 |
| E | 8 | 3 | `MMEC` | 22.3 | 6.73 | 6.2 |
| G | 13 | 1 | `MMGA` | 17.1 | 5.16 | 4.7 |
| G | 13 | 2 | `MMGB` | 21.2 | 6.41 | 5.9 |
| G | 13 | 3 | `MMGC` | 17.3 | 5.23 | 4.8 |
| H | 14 | 1 | `MMHA` | 27.4 | 8.28 | 7.6 |
| H | 14 | 2 | `MMHB` | 21.2 | 6.40 | 5.9 |
| H | 14 | 3 | `MMHC` | 16.7 | 5.06 | 4.6 |
| J | 16 | 1 | `MMJA` | 20.6 | 6.23 | 5.7 |
| J | 16 | 2 | `MMJB` | 19.3 | 5.83 | 5.4 |
| J | 16 | 3 | `MMJC` | 22.4 | 6.77 | 6.2 |
| K | 17 | 1 | `MMKA` | 20.2 | 6.11 | 5.6 |
| K | 17 | 2 | `MMKB` | 24.0 | 7.26 | 6.7 |
| K | 17 | 3 | `MMKC` | 17.7 | 5.34 | 4.9 |
| L | 19 | 1 | `MMLA` | 16.3 | 4.94 | 4.5 |
| L | 19 | 2 | `MMLB` | 18.4 | 5.56 | 5.1 |
| L | 19 | 3 | `MMLC` | 25.8 | 7.79 | 7.2 |
| N | 20 | 1 | `MMNA` | 27.1 | 8.18 | 7.5 |
| N | 20 | 2 | `MMNB` | 25.8 | 7.81 | 7.2 |
| N | 20 | 3 | `MMNC` | 20.5 | 6.18 | 5.7 |
| O | 22 | 1 | `MMOA` | 19.0 | 5.74 | 5.3 |
| O | 22 | 2 | `MMOB` | 21.2 | 6.40 | 5.9 |
| O | 22 | 3 | `MMOC` | 20.3 | 6.14 | 5.6 |
| P | 28 | 1 | `MMPA` | 16.6 | 5.02 | 4.6 |
| P | 28 | 2 | `MMPB` | 15.4 | 4.64 | 4.3 |
| P | 28 | 3 | `MMPC` | 21.8 | 6.59 | 6.0 |
| Q | 17 | 1 | `MMQA` | 21.2 | 6.41 | 5.9 |
| Q | 17 | 2 | `MMQB` | 23.5 | 7.09 | 6.5 |
| Q | 17 | 3 | `MMQC` | 19.3 | 5.82 | 5.3 |
| R | 19 | 1 | `MMRA` | 20.8 | 6.27 | 5.8 |
| R | 19 | 2 | `MMRB` | 22.4 | 6.75 | 6.2 |
| R | 19 | 3 | `MMRC` | 21.7 | 6.56 | 6.0 |
| S | 23 | 1 | `MMSA` | 23.2 | 7.00 | 6.4 |
| S | 23 | 2 | `MMSB` | 23.0 | 6.95 | 6.4 |
| S | 23 | 3 | `MMSC` | 17.6 | 5.33 | 4.9 |
| T | 23 | 1 | `MMTA` | 17.7 | 5.34 | 4.9 |
| T | 23 | 2 | `MMTB` | 19.0 | 5.75 | 5.3 |
| T | 23 | 3 | `MMTC` | 22.6 | 6.82 | 6.3 |

A full summary and brief QC of these data is provided (by Claude) in `notes/mm_short_reads_summary.md`, with every file listed in `notes/mm_short_read_files.tsv`.

# Analysis outline

The plan is to look for somatic mutations one branch at a time. All libraries in use are used together only once, at the start, to check and correct the genome. After that each branch is analysed on its own from its three samples, and the branches are compared only at the end.

| Stage | What happens | Data used |
|---|---|---|
| 0 | Read QC: adapter trimming only, and a check that every library is the same plant | each library alone |
| 1 | Genome step: check the genome against itself and against the reads (leave out contigs that repeat a chromosome, replace false second copies by N, and list the stretches that are not to be used), map all the libraries to the two haplotypes together, assemble the reads that do not map and add them to the genome as decoys for DNA from other organisms, map again, correct the genome where the short reads consistently disagree with it, map again, mask repeats, and mark the regions where reads can be placed with confidence | all libraries together (the only pooled step) |
| 2 | Alignments for each library, and its sequencing error rates measured from its own reads | each library alone |
| 3 | Counts of each base at every site, for each sample | each branch alone |
| 4 | Genotype likelihoods from those counts, computed without using the genome's base at the site | each branch alone |
| 5 | Notes on each candidate site (strand, position in the read, mapping quality, repeats), and a cross-check with two other variant callers | each branch alone |
| 6 | Controls through the same steps: sets of three samples from three different stems, mutations planted in the reads, and one sequencing run against the other | made-up branches |
| 7 | Comparison between branches | the results for each branch |

This is the plan as of December 2026. The stages are added to this repo as they are built. Each stage has its own folder, with its workflow and a report (the folder's `README.md`), and a short section below.

# Stage 0: Read QC

The workflow, and a full report with figures, are in [`stage_00_read_qc/`](stage_00_read_qc/).

* **Identity check: done.** A Mash sketch of each library's raw reads was compared with every other library and with the genome. All 48 libraries are the same plant as the genome, and the differences between libraries are almost all differences in depth.
* **DNA that is not in the genome.** Some libraries carry it, most of all `MMQB`, `MMSC` and `MMJC`. It is probably from microbes on or in the leaves, and it will be dealt with when the reads are mapped (stage 1).
* **Adapter trimming: done.** Adapters and very poor read pairs were removed with fastp, and nothing else was done to the reads. 99.76% of read pairs were kept.

To reproduce, from the top folder of the repo, in the conda environment of `environment.yml`:

```bash
snakemake -s stage_00_read_qc/Snakefile --sdm conda --cores 48 mash   # identity check
snakemake -s stage_00_read_qc/Snakefile --sdm conda --cores 48 trim   # adapter trimming
```

# Stage 1: Genome

The workflow, and a full report with figures, are in [`stage_01_genome/`](stage_01_genome/). The stage was closed on 15 December 2026. It checks the genome against itself and against the reads, corrects it, and maps all libraries to it. The later stages start from that mapping.

* **Contigs outside the chromosomes.** 274 of the 288 contigs that are not chromosomes repeat sequence that the genome already has, and are left out of the mapping reference. Fourteen stay in. Eight of those are from a fungus that is also in the short reads of the leaves.
* **False second copies.** 16 stretches that the genome holds twice and the tree has once are replaced by N in the mapping reference (7.1 Mbp, 0.67% of the nuclear genome). Most of it is on chromosomes 3 and 5 of the *decipiens*-like haplotype, which hold copies of the *virginea*-like chromosomes there.
* **Decoys for DNA of other organisms.** 0.82% of the reads did not map. They were assembled into 92,020 contigs (106.9 Mbp) and added to the reference as decoys: sequences on which nothing is called, and which give reads that are not the plant's a place to map. With them, 0.48% of the reads do not map. The decoys that can be named are mostly fungal. They took nothing from the plant: depth on the chromosomes changed by 0.014% at most in a library.
* **The genome has very few wrong bases.** In the 975 Mbp of normal read depth, 115 single bases have 90% or more of the reads against them. The errors of the genome are runs of one base that are a base short, the known weakness of Nanopore reads: a fifth of all runs of 10 bases, and half of all runs of 12.
* **The genome was corrected at 79,527 sites,** by one rule for every kind of change and every sequence. A site is changed if at least 90% of the reads do not show the genome's sequence, at least 50% agree on one alternative, and its read depth is between a quarter and double the usual depth. 78,935 of the changes are length changes in runs of one base, and 171 replace a base. The 21-mers of the reads fit the corrected genome better: its quality value by Merqury went from 56.3 to 58.0.
* **All libraries were mapped three times:** to the genome with the false copies masked, to that genome with decoys, and to the corrected genome. No read was lost. In the third mapping, which the later stages use, a median of 99.65% of a library's reads map. Depth per branch is 15.4× on each haplotype (11.8× for branch B, 13.3× to 17.7× for the others).
* **No change is undone by the third mapping.** With the rule of the correction applied to it, none of the 79,527 changes has 90% or more of the reads against the new sequence. 469 other sites would pass the rule now. They are listed and left as they are.
* **The mask.** No somatic mutation is called in 22.0 Mbp, 2.05% of the two haplotypes: the 7.1 Mbp that are N, and 14.9 Mbp that stay in the reference and are not used. Those are near-identical stretches that the tree has twice, arrays of repeats, stretches of odd read depth, and stretches where branches differ in read depth. The mask is one file, [`stage_01_genome/report_files/mask_round3.bed`](stage_01_genome/report_files/mask_round3.bed).
* **Branches differ in the number of copies at seven large stretches,** and the same groups of branches come up each time: A with D; G, H and P; K with Q; L, R, S and T; N with O. One is a deletion of about 100 kb that L, R, S and T share. 14,275 sites at which branches differ cleanly in the reads, found without a variant caller, fall into the same groups. This is the first signal of how the stems are related.
* **Libraries.** 47 of the 48 libraries are used. One library was labelled ambiguously and was not included: at sites that tell branches apart, its reads are those of L or R, not of B. `MMGA`, of branch G, holds reads of branch O, about a tenth of its reads. `MMEA`, of branch E, differs from the other two leaves of E in read depth at three stretches, and its reads are those of E. Both stay in their branches and are watched.
* **Duplicates.** 2.6% of read pairs are copies of another pair, most of them made within a sequencing run. Whether the libraries are PCR-free stays open, so no later step relies on it.
* **Written rules decide all of this.** No rule names a sequence or a position, so the stage can be run again on a new version of the genome.
* **Left for stage 2:** the read filters for calling, repeats, and the limits on read depth at a site.

To reproduce, from the top folder of the repo, in the conda environment of `environment.yml`, after the `trim` target of stage 0, run the targets one at a time, in this order:

```bash
snakemake -s stage_01_genome/Snakefile --cores 48 <target> --sdm conda

# the genome checked against itself, and the mapping reference
#   contigs  duplicates  unmasked  probe  copies  reference
# all libraries mapped, and the mapping checked
#   mapping  mapping_report
# the reads that did not map, assembled into decoys, and all libraries mapped again
#   unmapped_reads  unmapped_assembly  unmapped_describe  decoy_reference  decoy_trial  mapping_decoys  mapping_decoys_report
# where the reads disagree with the genome
#   read_classes  pileups  disagreement_sites  organelles  kmers
# the genome corrected, and all libraries mapped a third time
#   correction_pileups  correction  mapping_corrected
# the third mapping checked, the mask, the correction counted again, and the libraries checked
#   lists_corrected  mapping_corrected_report  mask  correction_recount  library_check
```

The report gives the full command for each target, with its options and run time, and says how to run the stage again on a new version of the genome. It also has the BLAST searches that name the fungus and the decoys, which need 319 GB of NCBI databases.
