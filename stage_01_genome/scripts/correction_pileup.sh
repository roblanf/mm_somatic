#!/usr/bin/env bash
# One piece of the reference, piled up for the correction: bcftools mpileup of the reads that the
# correction counts, one sample per branch. Run by stage_01_genome/Snakefile (rules cor_pileup and
# cor_org_pileup). It does what scripts/pileup_setting.sh does for the measurement, and writes one
# more table: the depth beside every listed insertion or deletion.
#
# Arguments, in this order:
#   bam        alignments of every library in use that reach the piece
#   region     the piece, as sequence:first-last (1-based); reads reach beyond it, positions do not
#   ref        the reference FASTA
#   groups     read group <tab> branch: the reads of a branch are one sample
#   expr       samtools filter expression: the reads that are counted
#   opts       options of bcftools mpileup
#   max_depth  reads at one position beyond this number are not read
#   min_reads, min_share   a position is listed if at least min_reads reads, and at least the share
#              min_share of the reads, do not show the reference
#   out_bcf    the listed positions, with the read counts per allele (AD), pooled and per branch
#   out_depth  sequence, depth, positions: how many positions of the piece have that many reads
#              counted (all alleles; substitution records only). Positions without any read are
#              not in the table
#   out_beside sequence, position, depth: for every listed insertion or deletion, the reads counted
#              as a base at its position, which is the base before the inserted or deleted bases
#              (the substitution record of the same position; NA if bcftools gave none). Fewer
#              reads are counted for or against a length change than cover the place, so this is
#              the depth that is compared with the depth of other positions
#   fetch      `all`: read the whole of bam (it holds one piece); `region`: bam is indexed and
#              holds more, read only the reads that reach the piece
#
# bcftools does not count: reads that did not map, secondary alignments, duplicates, bases below
# the base quality in opts, and one of two overlapping bases of a read pair.
set -euo pipefail
bam=$1; region=$2; ref=$3; groups=$4; expr=$5; opts=$6; max_depth=$7; min_reads=$8; min_share=$9
out_bcf=${10}; out_depth=${11}; out_beside=${12}; fetch=${13}

case "$fetch" in
    all) where=() ;;
    region) where=("$region") ;;
    *) echo "fetch must be all or region" >&2; exit 1 ;;
esac

fifo="${out_bcf}.fifo"
rm -f "$fifo"
mkfifo "$fifo"
trap 'rm -f "$fifo"' EXIT
: > "$out_beside"

# every record of the piece goes through the pipe. One branch of it counts positions by depth, and
# keeps the depth of the last substitution record for the insertion or deletion that follows it ...
bcftools query -f '%CHROM\t%POS\t%INFO/INDEL\t%INFO/AD\n' "$fifo" \
    | awk -F'\t' -v min_reads="$min_reads" -v min_share="$min_share" -v beside="$out_beside" '
          {n = split($4, a, ","); d = 0; for (i = 1; i <= n; i++) d += a[i]}
          $3 != "1" {h[$1 "\t" d]++; seq = $1; pos = $2; depth = d; next}
          d > 0 && d - a[1] >= min_reads && (d - a[1]) / d >= min_share {
              print $1 "\t" $2 "\t" ((seq == $1 && pos == $2) ? depth : "NA") > beside}
          END {for (k in h) print k "\t" h[k]}' \
    | LC_ALL=C sort -k1,1 -k2,2n > "$out_depth" &

# ... the other keeps the positions where reads disagree with the reference
# shellcheck disable=SC2086
samtools view -u -e "$expr" "$bam" "${where[@]}" \
    | bcftools mpileup -f "$ref" -t "$region" -G "$groups" $opts -d "$max_depth" -L "$max_depth" \
          -a FORMAT/AD,INFO/AD,INFO/ADF,INFO/ADR -Ou - \
    | tee "$fifo" \
    | bcftools view -i "(SUM(INFO/AD)-INFO/AD[0]) >= $min_reads && (SUM(INFO/AD)-INFO/AD[0])/SUM(INFO/AD) >= $min_share" \
          -Ob -o "$out_bcf"
wait
