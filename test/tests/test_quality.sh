#!/bin/bash
# Compare the actual trimming functions with the original PHRED calculation.
echo "=== quality arithmetic ==="

quality_tmp=$(mktemp -d "${TMPDIR:-/tmp}/bfq-quality-test.XXXXXX")
if [[ -z "$quality_tmp" ]]; then
    _log_fail "create quality-test directory"
    return 1
fi

for quality_tool in merge trimse trimpe; do
    for quality_char in signed unsigned; do
        if "${CC:-cc}" -O3 -std=gnu99 -f"${quality_char}"-char \
            -DBFQ_QUALITY_SOURCE="\"../src/bfq${quality_tool}.c\"" \
            -I../libs/libdeflate test_quality.c ../libs/libdeflate/libdeflate.a \
            -lz -lm -o "$quality_tmp/check"; then
            if "$quality_tmp/check"; then
                _log_pass "$quality_tool quality decisions ($quality_char char)"
            else
                _log_fail "$quality_tool quality decisions ($quality_char char)"
            fi
        else
            _log_fail "$quality_tool quality test compilation ($quality_char char)"
        fi
    done
done

rm -rf "$quality_tmp"
unset quality_tmp quality_tool quality_char
