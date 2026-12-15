# Every alignment of one library, sorted into classes: how it is paired, its mapping quality, how
# much of the read is clipped and at which end, how much the aligned part differs from the
# reference, and where it sits. Run by stage_01_genome/Snakefile (rule dis_read_classes) on the
# output of `samtools view` (no header; the sequence and quality columns are not needed).
#
# The classes are what the filters on reads are chosen from: every cutoff that could be applied to
# a read is a column here, kept at full resolution, so that any cutoff can be tried on the table
# afterwards without reading the alignments again. Nothing here applies a cutoff.
#
# Variables (-v):
#   classes   file: sequence <tab> class of the sequence (rule dis_sequence_classes)
#   bed       file: sequence, start, end (0-based, end not included), sorted and not overlapping:
#             the stretches that are masked or excluded from calling
#   decoy     prefix of the names of the decoys, with the underscore (a mate on a decoy)
#   minclip   a clipped end of at least this many bases is written to `breaks`
#   q         mapping quality from which a clipped end is counted as `hi` in `breaks`
#   breaks    output file for the clipped ends
#
# Output, tab-separated, one row per class (no header; scripts/read_filters.py names the columns):
#   kind       P primary alignment, S supplementary (a second part of a read that was split),
#              X secondary, U read that did not map
#   read       1 or 2
#   duplicate  1 if marked as a duplicate
#   pair       pp  flagged as a proper pair
#              np  both ends on the same sequence, not a proper pair
#              ms  mate on another sequence that is not a decoy
#              md  mate on a decoy
#              mu  mate did not map
#   mapq       mapping quality, 0 to 60
#   clip_pct   clipped bases as a percentage of the read, rounded up: 0 only if nothing is clipped,
#              so the alignments with clip_pct <= x are those with at most x% of the read clipped
#   clip_end   n none, 5 the start of the read as it was sequenced, 3 its end, b both
#   length     length of the read (clipped bases included), in classes of 25 bases: 0 (under 25),
#              25 (25 to 49) ... 150 (150 or more)
#   diff       differences (the NM tag: mismatches and bases in gaps) per 100 aligned bases, rounded
#              up: 0 only if there is none, 1 for up to 1 ... 20 for up to 20, 21 for more
#   mate_mapq  mapping quality of the mate (the MQ tag) in classes: 0, 1 (1 to 29), 30 (30 or
#              more), na (no mate mapped)
#   sequence_class   class of the sequence the alignment is on
#   in_stretch 1 if the alignment starts inside a stretch of `bed`
#   split      1 if the read has another part aligned elsewhere (the SA tag)
#   alignments, aligned_bases   the counts (aligned bases: bases of the read in M, =, X or I)
#
# `breaks`: sequence, position (1-based: the last aligned base before the clip), side (L: the clip
# is left of the position on the reference, R: right of it), mapping quality class (hi: at least
# `q`, lo: below), clipped ends.
BEGIN {
    FS = OFS = "\t"
    while ((getline line < classes) > 0) {split(line, f, "\t"); cls[f[1]] = f[2]}
    while ((getline line < bed) > 0) {split(line, f, "\t"); nb[f[1]]++; bs[f[1], nb[f[1]]] = f[2] + 0; be[f[1], nb[f[1]]] = f[3] + 0}
    dl = length(decoy)
}
{
    flag = $2 + 0
    rd = and(flag, 64) ? 1 : 2
    if (and(flag, 4)) {
        len = length($10); lc = (len >= 150) ? 150 : 25 * int(len / 25)
        key = "U" OFS rd OFS (and(flag, 1024) ? 1 : 0) OFS (and(flag, 8) ? "mu" : "ms") OFS 0 OFS 0 OFS "n" OFS lc OFS "na" OFS "na" OFS "unmapped" OFS 0 OFS 0
        n[key]++
        next
    }
    kind = and(flag, 2048) ? "S" : (and(flag, 256) ? "X" : "P")
    if (and(flag, 2)) pair = "pp"
    else if (and(flag, 8)) pair = "mu"
    else if ($7 == "=") pair = "np"
    else pair = (dl && substr($7, 1, dl) == decoy) ? "md" : "ms"

    # the CIGAR string: length of the read, aligned bases, the two clipped ends, span on the reference
    c = $6; len = 0; al = 0; lc = 0; rc = 0; span = 0
    if (c ~ /^[0-9]+M$/) {len = al = span = substr(c, 1, length(c) - 1) + 0}
    else {
        first = 1
        while (match(c, /^[0-9]+[MIDNSHP=X]/)) {
            k = substr(c, 1, RLENGTH - 1) + 0; o = substr(c, RLENGTH, 1); c = substr(c, RLENGTH + 1)
            if (o == "M" || o == "=" || o == "X") {al += k; len += k; span += k}
            else if (o == "I") {al += k; len += k}
            else if (o == "D" || o == "N") span += k
            else if (o == "S" || o == "H") {len += k; if (first) lc = k; else rc = k}
            first = 0
        }
    }
    clip = lc + rc
    pc = clip ? int((100 * clip - 1) / len) + 1 : 0
    if (!clip) end = "n"
    else if (lc && rc) end = "b"
    else if (and(flag, 16)) end = lc ? 3 : 5
    else end = lc ? 5 : 3

    nm = -1; mq = "na"; sa = 0
    for (i = 12; i <= NF; i++) {
        t = substr($i, 1, 5)
        if (t == "NM:i:") nm = substr($i, 6) + 0
        else if (t == "MQ:i:") {m = substr($i, 6) + 0; mq = (m >= 30) ? 30 : (m >= 1 ? 1 : 0)}
        else if (t == "SA:Z:") sa = 1
    }
    if (and(flag, 8)) mq = "na"
    if (nm < 0 || !al) d = "na"
    else if (!nm) d = 0
    else {x = 100 * nm / al; d = (x > 20) ? 21 : int(x) + (x > int(x))}
    lcl = (len >= 150) ? 150 : 25 * int(len / 25)

    # inside a stretch that is masked or excluded? The alignments come sorted by position
    seq = $3; pos = $4 + 0
    if (seq != last) {ptr = 1; last = seq}
    while (ptr <= nb[seq] && be[seq, ptr] < pos) ptr++
    inx = (ptr <= nb[seq] && bs[seq, ptr] < pos) ? 1 : 0

    key = kind OFS rd OFS (and(flag, 1024) ? 1 : 0) OFS pair OFS ($5 + 0) OFS pc OFS end OFS lcl OFS d OFS mq OFS ((seq in cls) ? cls[seq] : "unknown") OFS inx OFS sa
    n[key]++; b[key] += al

    if (kind != "X") {
        h = ($5 + 0 >= q) ? "hi" : "lo"
        if (lc >= minclip) br[seq OFS pos OFS "L" OFS h]++
        if (rc >= minclip) br[seq OFS (pos + span - 1) OFS "R" OFS h]++
    }
}
END {
    for (key in n) print key, n[key], b[key] + 0
    for (key in br) print key, br[key] > breaks
    close(breaks)
}
