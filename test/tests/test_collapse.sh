#!/bin/bash
# Tests for bfqutils collapse
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
source lib.sh
BFQ=$BFQUTILS

echo "=== collapse ==="

# Identical sequences become one record, in first-seen order, whatever their
# qualities; a sequence differing by one base or one length is its own record.
run_diff "collapse output" \
    expected/collapse_default.fa \
    $BFQ collapse -N fixtures/collapse.fq
run_diff_stderr "collapse summary" \
    expected/collapse_summary.txt \
    $BFQ collapse fixtures/collapse.fq
run_diff "collapse reads stdin and writes gzip" \
    expected/collapse_default.fa \
    bash -c "cat fixtures/collapse.fq | $BFQ collapse -N -Z 1 - | gzip -dc"

# The counts in the names add up, per sequence, to what sort | uniq -c finds.
per_seq() { awk '/^>/ { n = $0; sub(/.*_x/, "", n); next } { c[$0] += n }
                 END { for (s in c) print s "\t" c[s] }' | sort; }
truth() { awk 'NR % 4 == 2' | sort | uniq -c | awk '{ print $2 "\t" $1 }' | sort; }
_tmp=$(mktemp -d)
gzip -dc fixtures/testR1.fq.gz | truth > "$_tmp/truth"
if $BFQ collapse -N fixtures/testR1.fq.gz | per_seq | cmp -s - "$_tmp/truth"; then
    _log_pass "collapse counts match sort | uniq -c"
else
    _log_fail "collapse counts match sort | uniq -c"
fi

# A memory cap too small for every sequence makes collapse write out what it
# has and start again: sequences then repeat across records, but the counts
# still add up. 60,000 distinct 24-mers (each read twice) do not fit in 1 MB.
awk 'BEGIN { split("A C G T", b, " ")
             for (r = 0; r < 2; r++) for (i = 0; i < 60000; i++) {
                 s = ""; x = i
                 for (j = 0; j < 24; j++) { s = s b[x % 4 + 1]; x = int(x / 4) + j * 7 }
                 print "@r" r "_" i "\n" s "\n+\n" sprintf("%24s", "") }
           }' | tr ' ' 'F' > "$_tmp/many.fq"
truth < "$_tmp/many.fq" > "$_tmp/truth_many"
flushes=$($BFQ collapse -m 1 "$_tmp/many.fq" 2>&1 > "$_tmp/many.fa" | awk '$1 == "Flushes" { print $2 }')
if [[ "$flushes" -gt 0 ]] && per_seq < "$_tmp/many.fa" | cmp -s - "$_tmp/truth_many"; then
    _log_pass "collapse -m: counts add up across $flushes flushes"
else
    _log_fail "collapse -m: counts add up across flushes (flushes: $flushes)"
fi
rm -rf "$_tmp"

run_ok "collapse reads FASTA" \
    $BFQ collapse -N fixtures/reads.fa
run_fail "collapse: truncated input exits non-zero" \
    $BFQ collapse -N fixtures/truncated.fq.gz
run_fail "collapse: malformed input exits non-zero" \
    $BFQ collapse -N fixtures/bad_qual.fq
run_fail "collapse: -m 0 is rejected" \
    $BFQ collapse -N -m 0 fixtures/collapse.fq
