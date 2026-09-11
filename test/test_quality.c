#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include BFQ_QUALITY_SOURCE

/* Reference calculation from the original implementation. Keep its summation
 * order and strict comparison to detect changes at floating-point boundaries. */
static inline int original(kseq_t *read, const int trimQ, const int trimW) {
    double avgQual = 0;
    int toTrim = -1;
    if (read->seq.l >= trimW) {
        for (int i = read->seq.l - trimW; i > -1; i--) {
            avgQual = 0;
            for (int j = i; j < i + trimW; j++) {
                avgQual += pow(10, ((double) (read->qual.s[j] - 33) / (-10.0)));
            }
            avgQual /= trimW;
            if ((log10(avgQual) * -10.0) < (double) trimQ) {
                toTrim = i;
            } else {
                break;
            }
        }
        if (toTrim > -1) {
            read->seq.s[toTrim] = 0;
            read->qual.s[toTrim] = 0;
            read->seq.l = toTrim;
            read->qual.l = toTrim;
        }
    }
    return (int) read->seq.l;
}
static uint64_t state = 79213;
static long cases;

static unsigned next(void) {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return (unsigned) state;
}

static void check(const char *input, int len, int threshold, int window) {
    char s1[513], s2[513], q1[513], q2[513];
    memset(s1, 'A', len);
    s1[len] = 0;
    memcpy(s2, s1, len + 1);
    memcpy(q1, input, len);
    q1[len] = 0;
    memcpy(q2, q1, len + 1);
    kseq_t a = { .seq = { .s = s1, .l = len }, .qual = { .s = q1, .l = len } };
    kseq_t b = { .seq = { .s = s2, .l = len }, .qual = { .s = q2, .l = len } };
    bfq_quality_t quality;
    bfq_quality_init(&quality, threshold);
    int old = original(&a, threshold, window);
    int optimized = trim3p(&b, &quality, window);
    if (old != optimized || a.seq.l != b.seq.l || a.qual.l != b.qual.l ||
        memcmp(s1, s2, len + 1) || memcmp(q1, q2, len + 1)) {
        fprintf(stderr, "Mismatch len=%d Q=%d W=%d old=%d new=%d\n",
            len, threshold, window, old, optimized);
        exit(EXIT_FAILURE);
    }
    cases++;
}

int main(void) {
    char input[512];
    for (int q = 0; q <= 93; q++) {
        for (int w = 1; w <= 128; w++) {
            for (int delta = -1; delta <= 1; delta++) {
                int threshold = q + delta;
                if (threshold < 0 || threshold > 94) continue;
                memset(input, q + 33, w + 4);
                check(input, w + 4, threshold, w);
            }
        }
    }
    for (int n = 0; n < 100000; n++) {
        int len = next() % 301, window = 1 + next() % 320, threshold = next() % 95;
        for (int j = 0; j < len; j++) input[j] = 33 + next() % 94;
        if (n % 3 == 0) {
            for (int j = len / 2; j < len; j++) input[j] = 33 + next() % 20;
        }
        check(input, len, threshold, window);
    }
    /* Exercise all byte values to preserve the original char signedness. */
    for (int byte = 0; byte < 256; byte++) {
        memset(input, byte, 32);
        check(input, 32, 20, 5);
    }
    long naive = 0, guarded = 0;
    for (int threshold = 0; threshold <= 94; threshold++) {
        bfq_quality_t quality;
        bfq_quality_init(&quality, threshold);
        double mean = quality.threshold;
        for (int j = 0; j < 1024; j++) mean = nextafter(mean, 0.0);
        for (int j = 0; j < 2049; j++, mean = nextafter(mean, INFINITY)) {
            int old = log10(mean) * -10.0 < (double) threshold;
            naive += old != (mean > quality.threshold);
            guarded += old != bfq_quality_below(mean, &quality);
        }
    }
    printf("%ld complete-read comparisons passed; boundary mismatches: "
        "naive=%ld guarded=%ld\n", cases, naive, guarded);
    return guarded != 0;
}
