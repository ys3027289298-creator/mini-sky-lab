/* seam: automatic wrap-seam detection for tiled skybox textures.
 *
 * Criterion (circular scanline):
 *   gL = f(x) - f(x-1), gR = f(x+1) - f(x)
 *   u  = ||gL| - |gR|| / (|gL| + |gR|)        in [0,1]
 * A seam jump is one-sided: one neighbour difference carries the jump,
 * the other side is flat, so u -> 1. A cloud edge is a two-sided ramp,
 * both differences are comparable, so u -> 0. A magnitude gate rejects
 * flat/quantization regions, and a column-persistence test removes the
 * isolated one-sided pixels that ramp endpoints also produce.
 *
 * Default operating point comes from Monte Carlo calibration,
 * tools/seam_calibrate.py (see artifacts/seam_calibration.json):
 *   global mode    gate=8/255 tau=0.99  pixel FPR 0.97%, line FPR 0/500
 *                  (95% upper bound 0.76%)
 *   interface mode gate=3/255 tau=1.00  line FPR 0.8%, 95% upper 2.04%
 * Both line-level false-positive rates are inside the 5% budget.
 * tau=0.5 is never used: at gate=3/255 its held-out pixel FPR is 18.2%.
 *
 * This file checks the deterministic math and the detector pipeline;
 * statistical FPR/TPR numbers are the calibration script's responsibility.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define SEAM_TAU        0.99f
#define SEAM_GATE       (8.0f / 255.0f)
#define SEAM_IFACE_TAU  1.0f
#define SEAM_IFACE_GATE (3.0f / 255.0f)
#define SEAM_ROW_FRAC   0.25f

/* Unidirectionality index at column x on a circular row.
 * Returns -1.0f when the magnitude gate is not passed (flat/no decision).
 * The gate is expressed in 8-bit levels and compared with half an LSB of
 * slack, because texture values reach this function already quantized. */
static float seam_score(const float* row, int w, int x, float gate) {
    int xl = x == 0 ? w - 1 : x - 1;
    int xr = x == w - 1 ? 0 : x + 1;
    float gl = row[x] - row[xl];
    float gr = row[xr] - row[x];
    float al = fabsf(gl), ar = fabsf(gr);
    float den = al + ar;
    if (den + 0.5f / 255.0f < gate) return -1.0f;
    return fabsf(al - ar) / den;
}

/* Count, per column, rows whose score reaches tau. counts has w entries. */
static void seam_column_counts(const float* img, int w, int h,
                               float gate, float tau, int* counts) {
    memset(counts, 0, (size_t)w * sizeof(int));
    for (int y = 0; y < h; y++) {
        const float* row = img + (size_t)y * w;
        for (int x = 0; x < w; x++) {
            float u = seam_score(row, w, x, gate);
            if (u >= tau) counts[x]++;
        }
    }
}

/* Global scan: any persistent column is reported as a seam line.
 * Returns the column index, or -1 when nothing reaches the row fraction. */
static int seam_detect_global(const float* img, int w, int h,
                              float gate, float tau, float row_frac) {
    int* counts = (int*)malloc((size_t)w * sizeof(int));
    if (!counts) return -2;
    seam_column_counts(img, w, h, gate, tau, counts);
    int need = (int)ceilf(row_frac * (float)h);
    int best = -1;
    for (int x = 0; x < w; x++) {
        if (counts[x] >= need && (best < 0 || counts[x] > counts[best]))
            best = x;
    }
    free(counts);
    return best;
}

/* Interface scan: the skybox wrap longitude is known, so only the two
 * boundary columns are eligible. Returns 1 if the seam is present. */
static int seam_detect_interface(const float* img, int w, int h,
                                 float gate, float tau, float row_frac) {
    int need = (int)ceilf(row_frac * (float)h);
    int c0 = 0, c1 = 0;
    for (int y = 0; y < h; y++) {
        const float* row = img + (size_t)y * w;
        float u0 = seam_score(row, w, 0, gate);
        float u1 = seam_score(row, w, w - 1, gate);
        if (u0 >= tau) c0++;
        if (u1 >= tau) c1++;
    }
    return c0 >= need || c1 >= need;
}

/* ---------------- self-test fixtures and harness ---------------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static float clamp01(float v) { return v < 0 ? 0 : (v > 1 ? 1 : v); }

/* Seam-free fixture: flat sky with a full-height cloud edge shaped as a
 * symmetric integer-LSB triangle wave (rising staircase then falling
 * staircase) between equal-level plateaus. Every step is two-sided
 * (u = 0), and both ends ease back to the SAME base level, so no
 * one-sided jump exists anywhere. The wrap interface is flat. */
static void make_cloud_sky(float* img, int w, int h) {
    const int c = w / 2, half = 10, step_lsb = 4;
    for (int y = 0; y < h; y++) {
        float* row = img + (size_t)y * w;
        for (int x = 0; x < w; x++) {
            int lvl = 100;  /* base sky level */
            int d = x - c;
            int ad = d < 0 ? -d : d;
            if (ad < half)
                lvl += step_lsb * (half - ad);
            row[x] = (float)lvl / 255.0f;
        }
    }
}

/* Wrap-edge level mismatch in 8-bit levels on every row: only the last
 * texel changes, the row interior is untouched. */
static void add_wrap_seam(float* img, int w, int h, float amp_lsb) {
    for (int y = 0; y < h; y++) {
        float* row = img + (size_t)y * w;
        row[w - 1] = clamp01(row[w - 1] + amp_lsb / 255.0f);
    }
}

int main(void) {
    enum { W = 128, H = 48 };
    float* img = (float*)malloc((size_t)W * H * sizeof(float));
    if (!img) { printf("alloc failed\n"); return 2; }

    /* pure one-sided jump: gR carries A, gL is zero -> u must be 1 */
    float jump[5] = {0.4f, 0.4f, 0.4f, 0.5f, 0.5f};
    float u = seam_score(jump, 5, 3, 1e-6f);
    check("ideal_seam_score_one", fabsf(u - 1.0f) < 1e-6f);
    /* same jump at the wrap: circular indexing must give u = 1 too */
    float cjump[5] = {0.4f, 0.4f, 0.4f, 0.4f, 0.5f};
    u = seam_score(cjump, 5, 0, 1e-6f);
    check("wrap_seam_score_one", fabsf(u - 1.0f) < 1e-6f);
    /* two-sided symmetric ramp: equal |gL|,|gR| -> u must be 0 */
    float ramp[5] = {0.2f, 0.3f, 0.4f, 0.5f, 0.6f};
    u = seam_score(ramp, 5, 2, 1e-6f);
    check("cloud_ramp_score_zero", fabsf(u) < 1e-6f);
    /* flat region is gated out */
    float flat[5] = {0.5f, 0.5f, 0.5f, 0.5f, 0.5f};
    check("flat_gated_out", seam_score(flat, 5, 2, SEAM_GATE) < 0.0f);
    /* gate boundary: 8/255 total difference passes, 4/255 is rejected */
    float edge[5] = {0.5f, 0.5f, 0.5f, 0.5f + 8.0f / 255.0f,
                     0.5f + 8.0f / 255.0f};
    check("gate_inclusive", seam_score(edge, 5, 3, SEAM_GATE) >= 0.0f);
    float below[5] = {0.5f, 0.5f, 0.5f, 0.5f + 4.0f / 255.0f,
                      0.5f + 4.0f / 255.0f};
    check("gate_rejects_small", seam_score(below, 5, 3, SEAM_GATE) < 0.0f);

    /* boundedness over arbitrary quantized data */
    unsigned st = 2463534242u;
    int bounded = 1;
    for (int t = 0; t < 500; t++) {
        for (int i = 0; i < W; i++) {
            st ^= st << 13; st ^= st >> 17; st ^= st << 5;
            img[i] = (float)(st & 255u) / 255.0f;
        }
        for (int i = 0; i < W; i++) {
            float s = seam_score(img, W, i, 1e-6f);
            if (s >= 0.0f && (s < 0.0f || s > 1.0f + 1e-6f)) bounded = 0;
        }
    }
    check("score_bounded", bounded);

    /* seam-free cloud sky: neither mode may report a seam line */
    make_cloud_sky(img, W, H);
    int got = seam_detect_global(img, W, H, SEAM_GATE, SEAM_TAU,
                                 SEAM_ROW_FRAC);
    printf("null_global_column=%d (expect -1)\n", got);
    check("null_global_clean", got < 0);
    check("null_interface_clean",
          seam_detect_interface(img, W, H, SEAM_IFACE_GATE, SEAM_IFACE_TAU,
                                SEAM_ROW_FRAC) == 0);
    /* ramp interior columns never look one-sided despite large gradient */
    int interior_one_sided = 0;
    for (int x = W / 2 - 6; x <= W / 2 + 6; x++) {
        float s = seam_score(img, W, x, 1e-6f);
        if (s >= SEAM_TAU) interior_one_sided++;
    }
    check("ramp_interior_not_seam", interior_one_sided == 0);

    /* deterministic seam at the wrap: every row jumps by 12 levels.
     * Raising f(W-1) makes column 0 one-sided (its left neighbour across
     * the wrap now differs), so global mode localizes column 0. */
    add_wrap_seam(img, W, H, 12.0f);
    int col = seam_detect_global(img, W, H, SEAM_GATE, SEAM_TAU,
                                 SEAM_ROW_FRAC);
    printf("seam_global_column=%d (expect 0)\n", col);
    check("global_detects_seam", col == 0);
    check("interface_detects_seam",
          seam_detect_interface(img, W, H, SEAM_IFACE_GATE, SEAM_IFACE_TAU,
                                SEAM_ROW_FRAC) == 1);
    /* column 0 is exactly one-sided after the wrap mismatch */
    float su = seam_score(img, W, 0, SEAM_IFACE_GATE);
    check("seam_column_score_one", fabsf(su - 1.0f) < 1e-6f);

    /* persistence: a seam present in only 10% of rows must not fire at
     * the 25% row fraction, but must fire when the fraction is lowered */
    make_cloud_sky(img, W, H);
    for (int y = 0; y < H / 10; y++) {
        float* row = img + (size_t)y * W;
        row[W - 1] = clamp01(row[W - 1] + 12.0f / 255.0f);
    }
    check("short_seam_rejected",
          seam_detect_global(img, W, H, SEAM_GATE, SEAM_TAU,
                             SEAM_ROW_FRAC) < 0);
    check("short_seam_caught_at_low_frac",
          seam_detect_global(img, W, H, SEAM_GATE, SEAM_TAU, 0.05f) >= 0);

    free(img);
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
