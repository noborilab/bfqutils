#!/bin/bash
# Tests for input validation and gzip output options shared by all subcommands
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
source lib.sh
BFQ=$BFQUTILS

echo "=== input checks and gzip options ==="

# Before these checks, a truncated or malformed file was treated as a normal
# end of file: partial output and exit 0.
run_fail "truncated gzip input exits non-zero (trimse)" \
    $BFQ trimse -q fixtures/truncated.fq.gz
run_fail "truncated gzip input exits non-zero (stats)" \
    $BFQ stats fixtures/truncated.fq.gz
run_grep "truncated gzip input is reported" "truncated" \
    $BFQ trimse -q fixtures/truncated.fq.gz
run_ok "stats -n stops before the truncated part" \
    $BFQ stats -n 10 fixtures/truncated.fq.gz

run_fail "quality/sequence length mismatch exits non-zero" \
    $BFQ trimse -q fixtures/bad_qual.fq
run_grep "quality/sequence length mismatch is reported" "Malformed" \
    $BFQ trimse -q fixtures/bad_qual.fq
run_fail "FASTA input exits non-zero" \
    $BFQ trimse -q fixtures/reads.fa

# Paired files must have the same number of reads, in either direction.
run_fail "R2 with fewer reads exits non-zero (merge)" \
    $BFQ merge -q fixtures/trimpe_r1.fq fixtures/trimpe_r2_first.fq
run_fail "R2 with more reads exits non-zero (merge)" \
    $BFQ merge -q fixtures/trimpe_r2_first.fq fixtures/trimpe_r2.fq
run_grep "R2 with more reads is reported (trimpe)" "has more" \
    $BFQ trimpe -q -i fixtures/trimpe_r2_first.fq fixtures/trimpe_r2.fq

# Read names must match between mates, ignoring /1 and /2 suffixes.
run_fail "mismatched read names exit non-zero (merge)" \
    $BFQ merge -q fixtures/trimpe_r1.fq fixtures/trimpe_r2_renamed.fq
run_grep "mismatched read names are reported (trimpe)" "mismatched names" \
    $BFQ trimpe -q -i fixtures/trimpe_r1.fq fixtures/trimpe_r2_renamed.fq
run_ok "-P skips the read name check" \
    $BFQ merge -q -P fixtures/trimpe_r1.fq fixtures/trimpe_r2_renamed.fq
run_ok "/1 and /2 name suffixes are accepted" \
    $BFQ trimpe -q -i fixtures/slash_r1.fq fixtures/slash_r2.fq

# Empty input should report 0.00%, not nan%.
run_no_match_stderr() {
    local name=$1 pattern=$2; shift 2
    if "$@" 2>&1 >/dev/null | grep -q "$pattern"; then
        _log_fail "$name (pattern '$pattern' found in stderr)"
    else
        _log_pass "$name"
    fi
}
run_no_match_stderr "empty input: no nan in merge summary" "nan" \
    $BFQ merge fixtures/empty.fq fixtures/empty.fq
run_no_match_stderr "empty input: no nan in trimse summary" "nan" \
    $BFQ trimse fixtures/empty.fq

# -Z sets the compression level (and implies -z); output is unchanged once
# decompressed.
plain_out=$($BFQ merge -q fixtures/testR1.fq.gz fixtures/testR2.fq.gz 2>/dev/null)
z1_out=$($BFQ merge -q -Z 1 fixtures/testR1.fq.gz fixtures/testR2.fq.gz 2>/dev/null | gunzip)
if [[ -n "$plain_out" && "$plain_out" == "$z1_out" ]]; then
    _log_pass "-Z 1 output matches plain output after gunzip"
else
    _log_fail "-Z 1 output differs from plain output"
fi
run_fail "-Z 13 rejected" $BFQ trimse -Z 13 fixtures/testR1.fq.gz
run_fail "stats -Z without -O rejected" $BFQ stats -Z 1 fixtures/testR1.fq.gz

# trimpe compresses output files ending in .gz even without -z.
gz_tmp=$(mktemp -d "${TMPDIR:-/tmp}/bfq-input-test.XXXXXX")
if $BFQ trimpe -q -1 "$gz_tmp/r1.fq.gz" -2 "$gz_tmp/r2.fq" \
        fixtures/testR1.fq.gz fixtures/testR2.fq.gz 2>/dev/null \
    && gzip -t "$gz_tmp/r1.fq.gz" 2>/dev/null \
    && ! gzip -t "$gz_tmp/r2.fq" 2>/dev/null; then
    _log_pass "trimpe gzips only the output file ending in .gz"
else
    _log_fail "trimpe .gz output detection"
fi
rm -rf "$gz_tmp"
unset gz_tmp plain_out z1_out

summary
