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

Briefly, there are 11 full length chromosomes in each of the nuclear files. The plastid is complete and circular, and high quality. The mitochondrion is in 2 linear and 1 circular fragment and is much less certain.

A full summary and brief QC of these data is provided (by Claude) in `notes/mm_genome_summary.md`

Raw short read sequencing data. 