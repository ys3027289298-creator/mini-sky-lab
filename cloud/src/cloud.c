/* cloud: layered (slab) clouds, fixed vs density-adaptive layering.
 *
 * A volumetric cloud on mobile is drawn as n semi-transparent sheets.
 * Each sheet may carry at most ALPHA_CAP opacity (fully opaque sheets
 * would hide the layers behind them and kill the depth cue), so n
 * sheets can express occlusions in
 *
 *     [0, 1 - (1 - alpha_cap)^n].
 *
 * To match the analytic occlusion of an optical depth tau,
 * A(tau) = 1 - exp(-tau), the smallest sufficient count is
 *
 *     n_min(tau) = ceil( tau / -ln(1 - alpha_cap) ).
 *
 * tau is largest through the cloud core and falls to zero at the rim,
 * so n_min follows the density field: a fixed count either overspends
 * on thin cells or under-serves the core.  The catch is that adaptive
 * layering has to re-cut the planes every frame, so it only pays off
 * while the cloud deforms; a frozen plan drifts by
 *
 *     |exp(-tau_build) - exp(-tau_now)|
 *
 * in core occlusion.
 */
#include <stdio.h>
#include <math.h>
#include <time.h>

#define ALPHA_CAP 0.25f
#define TAU_CORE 4.0f
#define STATIC_LAYERS 8

/* opacity of one sheet, cap included: the per-sheet budget */
static float alpha_cap = ALPHA_CAP;

/* optical depth one saturated sheet can encode: -ln(1 - cap) */
static float sheet_tau(float cap) {
    if (cap <= 0.0f || cap >= 1.0f) return -1.0f;
    return -logf(1.0f - cap);
}

/* smallest sheet count that reaches A(tau) without any sheet exceeding
   the cap; tau is the optical depth along the view ray for that cell */
static int min_layers(float tau, float cap) {
    if (tau < 0.0f || cap <= 0.0f || cap >= 1.0f) return -1;
    if (tau == 0.0f) return 0;
    float s = sheet_tau(cap);
    if (s <= 0.0f) return -1;
    return (int)ceilf(tau / s);
}

/* per-sheet alpha that spreads tau over n sheets, clamped to the cap */
static float sheet_alpha(float tau, int n, float cap) {
    if (n <= 0 || tau < 0.0f || cap <= 0.0f) return 0.0f;
    float a = 1.0f - expf(-tau / (float)n);
    return a > cap ? cap : a;
}

/* 8-bit sheet opacity, as stored in a texture */
static float quantize8(float a) {
    int q = (int)lrintf(a * 255.0f);
    if (q < 0) q = 0;
    if (q > 255) q = 255;
    return (float)q / 255.0f;
}

/* occlusion of the stack; with n < n_min the cap limits it below A(tau) */
static float layers_opacity(float tau, int n, float cap) {
    if (n <= 0) return 0.0f;
    float a = quantize8(sheet_alpha(tau, n, cap));
    float t = 1.0f - a;
    float tn = 1.0f;
    for (int i = 0; i < n; i++) tn *= t;
    return 1.0f - tn;
}

/* analytic occlusion the stack is trying to reproduce */
static float analytic_opacity(float tau) {
    return 1.0f - expf(-tau);
}

/* frozen plan built at tau_build, viewed when the density reads tau_now */
static float stale_error(float tau_build, float tau_now) {
    return fabsf(expf(-tau_build) - expf(-tau_now));
}

/* largest |tau_now - tau_build| that keeps core occlusion within eps.
   dA/dtau = exp(-tau); if exp(-tau) <= eps even full occlusion fits. */
static float tau_budget(float tau, float eps) {
    if (tau < 0.0f || eps <= 0.0f) return -1.0f;
    float t = expf(-tau);
    if (t <= eps) return INFINITY;
    return -logf(1.0f - eps / t);
}

/* tau drift per second at which a frozen plan crosses eps in one frame */
static float crossover_rate(float tau, float eps, float frame_dt) {
    if (frame_dt <= 0.0f) return -1.0f;
    float b = tau_budget(tau, eps);
    if (isinf(b)) return INFINITY;
    return b / frame_dt;
}

/* optical depth profile: tau0 at the core, falling to 0 at r = 1 */
static float tau_profile(float tau0, float r) {
    if (r < 0.0f) r = 0.0f;
    if (r >= 1.0f) return 0.0f;
    float u = 1.0f - r * r;
    return tau0 * u * sqrtf(u);
}

/* ---------------- benchmark: fixed vs adaptive per frame ---------------- */

#define BENCH_R 64
#define BENCH_A 64
#define BENCH_CELLS (BENCH_R * BENCH_A)
#define BENCH_FRAMES 400

/* fixed plan: STATIC_LAYERS planes at constant depths, alpha per cell
   baked once; adaptive plan: n and depths recomputed for every cell */
static float fixed_depth[STATIC_LAYERS];
static float fixed_alpha[BENCH_R];
static double fixed_plan_us, fixed_full_us;
static double adapt_plan_us, adapt_full_us;

static double now_us(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e6 + (double)ts.tv_nsec * 1e-3;
}

/* per-cell radial index for the benchmark grid */
static float cell_r(int i) {
    int ri = i % BENCH_R;
    return sqrtf(((float)ri + 0.5f) / (float)BENCH_R);
}

static float bench_sample(float r, float z) {
    float d = 1.0f - z * z;
    if (d < 0.0f) d = 0.0f;
    return (1.0f - r * r) * d;
}

static void bench_build(void) {
    for (int j = 0; j < STATIC_LAYERS; j++)
        fixed_depth[j] = ((float)j + 0.5f) / (float)STATIC_LAYERS;
    for (int i = 0; i < BENCH_R; i++) {
        float r = cell_r(i);
        fixed_alpha[i] = quantize8(sheet_alpha(tau_profile(TAU_CORE, r),
                                               STATIC_LAYERS, alpha_cap));
    }
}

/* planning only: emit layer depths/alphas */
static void bench_plan_fixed(volatile float* sink) {
    float acc = 0.0f;
    for (int i = 0; i < BENCH_CELLS; i++) {
        float a = fixed_alpha[i % BENCH_R];
        for (int j = 0; j < STATIC_LAYERS; j++) acc += fixed_depth[j] * a;
    }
    *sink = acc;
}

static void bench_plan_adapt(volatile float* sink) {
    float acc = 0.0f;
    for (int i = 0; i < BENCH_CELLS; i++) {
        float r = cell_r(i);
        float tau = tau_profile(TAU_CORE, r);
        int n = min_layers(tau, alpha_cap);
        if (n > 0) {
            float a = quantize8(sheet_alpha(tau, n, alpha_cap));
            float inv = 1.0f / (float)n;
            for (int j = 0; j < n; j++) acc += ((float)j + 0.5f) * inv * a;
        }
    }
    *sink = acc;
}

/* planning + per-layer density sample and blend (what a real pass costs) */
static void bench_full_fixed(volatile float* sink) {
    float acc = 0.0f;
    for (int i = 0; i < BENCH_CELLS; i++) {
        float r = cell_r(i);
        float a = fixed_alpha[i % BENCH_R];
        for (int j = 0; j < STATIC_LAYERS; j++) {
            float s = bench_sample(r, fixed_depth[j]);
            acc += acc * (1.0f - a) + a * s;
        }
    }
    *sink = acc;
}

static void bench_full_adapt(volatile float* sink) {
    float acc = 0.0f;
    for (int i = 0; i < BENCH_CELLS; i++) {
        float r = cell_r(i);
        float tau = tau_profile(TAU_CORE, r);
        int n = min_layers(tau, alpha_cap);
        if (n <= 0) continue;
        float a = quantize8(sheet_alpha(tau, n, alpha_cap));
        float inv = 1.0f / (float)n;
        for (int j = 0; j < n; j++) {
            float s = bench_sample(r, ((float)j + 0.5f) * inv);
            acc += acc * (1.0f - a) + a * s;
        }
    }
    *sink = acc;
}

static void bench_run(void) {
    volatile float sink = 0.0f;
    double t0, t1;

    bench_build();

    t0 = now_us();
    for (int f = 0; f < BENCH_FRAMES; f++) bench_plan_fixed(&sink);
    t1 = now_us();
    fixed_plan_us = (t1 - t0) / BENCH_FRAMES;

    t0 = now_us();
    for (int f = 0; f < BENCH_FRAMES; f++) bench_plan_adapt(&sink);
    t1 = now_us();
    adapt_plan_us = (t1 - t0) / BENCH_FRAMES;

    t0 = now_us();
    for (int f = 0; f < BENCH_FRAMES; f++) bench_full_fixed(&sink);
    t1 = now_us();
    fixed_full_us = (t1 - t0) / BENCH_FRAMES;

    t0 = now_us();
    for (int f = 0; f < BENCH_FRAMES; f++) bench_full_adapt(&sink);
    t1 = now_us();
    adapt_full_us = (t1 - t0) / BENCH_FRAMES;

    (void)sink;
}

/* ---------------- self test ---------------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* one sheet at the cap encodes -ln(0.75) = 0.2877 of optical depth */
    check("sheet_tau", fabsf(sheet_tau(0.25f) - 0.28768207f) < 1e-5f);
    check("sheet_tau_bad", sheet_tau(0.0f) < 0.0f);

    /* tau = 4 needs ceil(4 / 0.2877) = 14 sheets; this is the core */
    check("min_layers_core", min_layers(4.0f, 0.25f) == 14);
    check("min_layers_half_radius", min_layers(2.598f, 0.25f) == 10);
    check("min_layers_thin", min_layers(0.001f, 0.25f) == 1);
    check("min_layers_zero", min_layers(0.0f, 0.25f) == 0);
    check("min_layers_bad", min_layers(-1.0f, 0.25f) == -1);

    /* layers follow the density field: high in the core, low at the rim */
    int n_core = min_layers(tau_profile(TAU_CORE, 0.0f), 0.25f);
    int n_mid = min_layers(tau_profile(TAU_CORE, 0.5f), 0.25f);
    int n_rim = min_layers(tau_profile(TAU_CORE, 0.9f), 0.25f);
    check("layers_fall_off", n_core > n_mid && n_mid > n_rim);
    check("profile_edge_zero", tau_profile(TAU_CORE, 1.0f) == 0.0f);

    /* n_min reproduces the analytic occlusion up to 8-bit rounding */
    float truth = analytic_opacity(4.0f);
    float cov_adapt = layers_opacity(4.0f, 14, 0.25f);
    check("nmin_reaches_truth", fabsf(cov_adapt - truth) < 1e-3f);

    /* fewer sheets than n_min cannot reach it: the cap saturates */
    float cov8 = layers_opacity(4.0f, STATIC_LAYERS, 0.25f);
    check("under_layers_capped", cov8 < truth - 0.05f);
    /* the cap bound applies to the stored 8-bit alpha, which rounds up */
    float a8 = quantize8(0.25f);
    check("coverage_range",
          cov8 >= 0.0f &&
          cov8 <= 1.0f - powf(1.0f - a8, (float)STATIC_LAYERS) + 1e-6f);
    check("opacity_bounded", layers_opacity(1e6f, 200, 0.25f) <= 1.0f);

    /* stale plan: no drift when tau matches, bounded by the budget */
    check("stale_zero", stale_error(4.0f, 4.0f) < 1e-7f);
    float budget = tau_budget(4.0f, 0.002f);
    check("budget_exact", fabsf(stale_error(4.0f, 4.0f + budget) - 0.002f) < 1e-5f);
    /* thin cloud has the steeper A(tau), so it forgives less drift */
    check("budget_thin_tighter", tau_budget(1.0f, 0.002f) < tau_budget(4.0f, 0.002f));
    check("budget_infinite_when_dark",
          isinf(tau_budget(8.0f, 0.002f)));

    /* crossover: tau drift per second that eats the whole budget in one
       frame at 60 Hz */
    float rate = crossover_rate(4.0f, 0.002f, 1.0f / 60.0f);
    check("crossover_positive", rate > 0.0f && !isinf(rate));
    check("crossover_scales_with_fps",
          fabsf(crossover_rate(4.0f, 0.002f, 1.0f / 120.0f) - 2.0f * rate) < 1e-4f);

    /* adaptive spends fewer cell-layers than a uniformly safe fixed plan */
    int total_adapt = 0, total_fixed14 = 0;
    for (int i = 0; i < BENCH_R; i++) {
        float r = cell_r(i);
        total_adapt += min_layers(tau_profile(TAU_CORE, r), 0.25f);
        total_fixed14 += 14;
    }
    check("adaptive_cheaper", total_adapt > 0 && total_adapt < total_fixed14);

    /* core occlusion error: fixed 8 layers vs density-adaptive */
    float err_fixed = fabsf(analytic_opacity(4.0f) - cov8);
    float err_adapt = fabsf(analytic_opacity(4.0f) - cov_adapt);
    check("adaptive_better_at_core", err_adapt < err_fixed * 0.1f);

    /* 20% density growth: a frozen plan drifts, the adaptive one tracks */
    float tau_hi = 4.8f;
    float stale = stale_error(4.0f, tau_hi);
    int n_hi = min_layers(tau_hi, 0.25f);
    float err_adapt_hi = fabsf(analytic_opacity(tau_hi) -
                               layers_opacity(tau_hi, n_hi, 0.25f));
    check("stale_plan_drifts", stale > 0.005f);
    check("adaptive_tracks", err_adapt_hi < 0.001f);

    printf("n_core=%d n_mid=%d n_rim=%d\n", n_core, n_mid, n_rim);
    printf("coverage_core=%.6f\n", cov_adapt);
    printf("err_core_fixed8=%.6f err_core_adapt=%.6f\n", err_fixed, err_adapt);
    printf("stale_err_20pct=%.6f err_adapt_20pct=%.6f\n", stale, err_adapt_hi);
    printf("tau_budget_eps0.002=%.4f crossover_tau_per_s_60hz=%.2f\n",
           budget, rate);
    printf("cell_layers_adapt=%d cell_layers_fixed14=%d\n",
           total_adapt, total_fixed14);

    bench_run();
    printf("plan_us_fixed=%.3f plan_us_adapt=%.3f plan_ratio=%.2f\n",
           fixed_plan_us, adapt_plan_us,
           fixed_plan_us > 0.0 ? adapt_plan_us / fixed_plan_us : -1.0);
    printf("full_us_fixed=%.3f full_us_adapt=%.3f full_ratio=%.2f\n",
           fixed_full_us, adapt_full_us,
           fixed_full_us > 0.0 ? adapt_full_us / fixed_full_us : -1.0);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
