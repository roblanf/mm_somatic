#!/usr/bin/env bash
# One chunk of the reference under one setting of the read filters: bcftools mpileup of the reads
# that pass the filter, one sample per branch. Run by stage_01_genome/Snakefile (rule dis_pileup).
#
# Arguments, in this order:
#   bam        all alignments of the chunk, every library in use (rule dis_chunk_bam)
#   region     the chunk, as sequence:first-last (1-based); reads reach beyond it, positions do not
#   ref        the reference FASTA
#   groups     read group <tab> branch: the reads of a branch are one sample
#   expr       samtools filter expression: the reads that are kept
#   opts       options of bcftools mpileup that belong to the setting
#   max_depth  reads at one position beyond this number are not read
#   min_reads, min_share   a position is listed if at least min_reads reads, and at least the share
#              min_share of the reads, do not show the reference
#   out_bcf    the listed positions, with the read counts per allele (AD), pooled and per branch
#   out_depth  sequence, depth, positions: how many positions of the chunk have that many reads
#              counted (all alleles; substitution records only). Positions without any read are
#              not in the table
#
# bcftools does not count: reads that did not map, secondary alignments, duplicates, bases below
# the base quality of the setting, and one of two overlapping bases of a read pair.
set -euo pipefail
bam=$1; region=$2; ref=$3; groups=$4; expr=$5; opts=$6; max_depth=$7; min_reads=$8; min_share=$9
out_bcf=${10}; out_depth=${11}

fifo="${out_bcf}.fifo"
rm -f "$fifo"
mkfifo "$fifo"
trap 'rm -f "$fifo"' EXIT

# every position of the chunk goes through the pipe: one branch of it counts positions by depth ...
bcftools query -e 'INFO/INDEL=1' -f '%CHROM\t%INFO/AD\n' "$fifo" \
    | awk -F'\t' '{n = split($2, a, ","); d = 0; for (i = 1; i <= n; i++) d += a[i]; h[$1 "\t" d]++}
                  END {for (k in h) print k "\t" h[k]}' \
    | LC_ALL=C sort -k1,1 -k2,2n > "$out_depth" &

# ... the other keeps the positions where reads disagree with the reference
# shellcheck disable=SC2086
samtools view -u -e "$expr" "$bam" \
    | bcftools mpileup -f "$ref" -t "$region" -G "$groups" $opts -d "$max_depth" -L "$max_depth" \
          -a FORMAT/AD,INFO/AD,INFO/ADF,INFO/ADR -Ou - \
    | tee "$fifo" \
    | bcftools view -i "(SUM(INFO/AD)-INFO/AD[0]) >= $min_reads && (SUM(INFO/AD)-INFO/AD[0])/SUM(INFO/AD) >= $min_share" \
          -Ob -o "$out_bcf"
wait
