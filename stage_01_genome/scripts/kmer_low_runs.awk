# The read count of the k-mer that starts at every position of the reference, tallied.
#
# Input: the output of `meryl-lookup -wig-count`, which lists, sequence by sequence, the
# 1-based start of every k-mer of the sequence that is in the database, with its count there.
# A position that is not listed has a k-mer that the reads do not have at all (count 0), or a
# k-mer that holds an N.
#
#   -v k=      k-mer length
#   -v low=    a k-mer is `low` if its count is under this
#   -v cap=    counts above this are tallied as this
#   -v fai=    index of the sequence file, for the lengths
#   -v runs=   output file for the runs of low k-mers
#
# Standard output: sequence, count, k-mers with that count (count 0 is not written here: it is
# every k-mer of the sequence that is not in another row).
# runs: sequence, start (0-based), end of the bases that the low k-mers cover, k-mers in the run,
# lowest count in the run. Consecutive low k-mers make one run.

function close_run() {
    if (run_n > 0)
        print seq, run_start - 1, run_end + k - 1, run_n, run_min > runs
    run_n = 0
}
function low_kmer(p, c) {
    if (run_n > 0 && p == run_end + 1) {
        run_end = p; run_n++
        if (c < run_min) run_min = c
    } else {
        close_run()
        run_start = p; run_end = p; run_n = 1; run_min = c
    }
}
function absent(from, to,    n) {          # k-mers from..to are not in the database
    if (to < from) return
    if (run_n > 0 && from == run_end + 1) {
        run_end = to; run_n += to - from + 1; run_min = 0
    } else {
        close_run()
        run_start = from; run_end = to; run_n = to - from + 1; run_min = 0
    }
}
function end_sequence() {
    if (seq == "") return
    absent(prev + 1, len[seq] - k + 1)
    close_run()
}
BEGIN {
    FS = OFS = "\t"
    while ((getline line < fai) > 0) { split(line, f, "\t"); len[f[1]] = f[2] }
}
/^variableStep/ {
    end_sequence()
    split($0, f, "chrom="); seq = f[2]; sub(/[ \t].*/, "", seq)
    prev = 0
    next
}
{
    p = $1 + 0; c = $2 + 0
    absent(prev + 1, p - 1)
    if (c < low) low_kmer(p, c)
    else close_run()
    n[seq, (c > cap ? cap : c)]++
    seen[seq] = 1
    prev = p
}
END {
    end_sequence()
    for (key in n) { split(key, f, SUBSEP); print f[1], f[2], n[key] }
}
