# Quality-trimming optimization experiment — 2026-09-11

The change replaces per-base `pow()` calls with a 256-entry error-probability
lookup table initialized once per input file or file pair. It normally compares
the mean error probability against a precomputed threshold instead of calling
`log10()`. Within a relative distance of `1e-12` from the threshold, it retains
the original `log10()` expression and strict comparison. The window summation
order is unchanged. The table adds about 2 KB of working memory.

The direct probability comparison alone changed 554 of 194,655 deliberately
chosen floating-point boundary cases on this machine. The guarded comparison
matched the original in all of them. This is a numerical fallback, not a
change to the requested quality cutoff.

## Validation

- Release build: `make -B release`; full suite: **68/68 passed**.
- The new tests compare each command's actual trimming function with the original
  calculation: 136,224 complete-read cases per build, covering homogeneous
  qualities, random qualities, low-quality tails, empty reads, oversized
  windows, and every byte value. All three commands pass with both signed and
  unsigned `char` (817,344 complete-read comparisons total).
- Each of those six builds also passes the 194,655 boundary comparisons.
- Complete output files (decompressed for gzip runs), including paired and
  singleton outputs, and stderr summaries match between baseline and candidate
  for all 12 benchmark configurations.
- The sandbox prevents some existing tests from reopening `/dev/stdout` for
  output. The full suite passed outside that sandbox; the baseline exhibits the
  same restriction inside it.

## Timings

Apple arm64 macOS, Apple Clang 21.0.0, `-O3 -std=gnu99`, the same bundled zlib
archive for both builds. Baseline source commit:
`c848439428ad9c2b7de0f0bc0113cc56b729577a`.

Both workloads use gzip input. The fixture workload repeats the 250-pair
repository fixture 800 times (200,000 pairs). The mixed workload contains
100,000 simulated PE150 pairs, deterministic seed 197, random inserts of
30–300 bases, adapter read-through for short inserts, and independently sampled
qualities Q25–40. Half the reads receive a 1–50-base Q2–15 tail. `trimse` uses R1.

Times are medians of three runs after one warm-up, with baseline/candidate
execution order shuffled. Output is written to `/dev/null` during timing;
compression still runs when requested. Input generation and output equality
checks are outside the timed region. No concurrent benchmark or test jobs were
started by the agent during this final measurement.

| Workload | Command | Output | Baseline (s) | Optimized (s) | Time reduction |
|---|---|---|---:|---:|---:|
| fixture | `merge` | plain | 0.665 | 0.501 | 24.8% |
| fixture | `merge` | gzip | 0.696 | 0.565 | 18.8% |
| fixture | `trimse` | plain | 0.279 | 0.193 | 30.9% |
| fixture | `trimse` | gzip | 0.298 | 0.210 | 29.5% |
| fixture | `trimpe` | plain | 0.627 | 0.531 | 15.4% |
| fixture | `trimpe` | gzip | 0.729 | 0.632 | 13.3% |
| mixed | `merge` | plain | 0.519 | 0.437 | 15.9% |
| mixed | `merge` | gzip | 0.951 | 0.910 | 4.3% |
| mixed | `trimse` | plain | 0.232 | 0.219 | 5.8% |
| mixed | `trimse` | gzip | 0.674 | 0.650 | 3.5% |
| mixed | `trimpe` | plain | 0.456 | 0.433 | 5.2% |
| mixed | `trimpe` | gzip | 1.369 | 1.332 | 2.7% |

These are small local experiments, not production-library performance claims.
The fixture compresses unusually well. Several subsecond measurements vary
noticeably (especially mixed/merge/plain), so the exact percentages should not
be overinterpreted. On the varied simulated workload, compressed-output gains
are only about 3–4%; output compression dilutes the computational improvement.
The change is worth keeping as a small optimization, but does not replace
profiling representative libraries before undertaking threading.

Raw samples: [quality_benchmark.json](quality_benchmark.json).
Reproducible workload and comparison runner:
[benchmark_quality.py](benchmark_quality.py).

## Reproduce

From the repository root, using the same compiler and zlib archive for both:

```bash
quality_baseline_dir=$(mktemp -d)
git archive c848439428ad9c2b7de0f0bc0113cc56b729577a src | tar -x -C "$quality_baseline_dir"
cc -O3 -std=gnu99 "$quality_baseline_dir"/src/bfq{utils,merge,trimse,trimpe,stats}.c libs/zlib/libz.a -lm -o "$quality_baseline_dir/bfqutils"
make -B release
python3 test/benchmark_quality.py "$quality_baseline_dir/bfqutils" ./bfqutils --output /tmp/bfq-quality-results.json
```
