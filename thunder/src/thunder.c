/* thunder: delay, roll duration, air-absorption cutoff, and parameter smoothing.
   A bolt is a segment; the player hears the nearest point first and the far end last. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float x, y, z; } V3;

#define SOUND_MPS       340.0f   /* speed of sound, m/s */
#define ABSORB_A        3.7f     /* air absorption, dB/km at 1 kHz */
#define ABSORB_N        1.85f    /* absorption grows as f^n */
#define CUTOFF_LOSS_DB  40.0f    /* total absorption at the cutoff, dB */
#define CUTOFF_MIN_HZ   80.0f
#define CUTOFF_MAX_HZ   8000.0f

#define FRAME_DT        (1.0f / 60.0f)
#define EPS_STEP        0.01f    /* relative cutoff change per frame that is inaudible */
#define EPS_LAG         0.03f    /* relative cutoff lag that is inaudible */
#define TAU_MIN         0.05f
#define TAU_MAX         8.0f

static float v3_dist(V3 a, V3 b) {
    float dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

/* point on segment ab closest to p */
static V3 closest_on_segment(V3 a, V3 b, V3 p) {
    V3 ab = { b.x - a.x, b.y - a.y, b.z - a.z };
    V3 ap = { p.x - a.x, p.y - a.y, p.z - a.z };
    float denom = ab.x * ab.x + ab.y * ab.y + ab.z * ab.z;
    float t = 0.0f;
    if (denom > 1e-9f)
        t = (ap.x * ab.x + ap.y * ab.y + ap.z * ab.z) / denom;
    if (t < 0.0f) t = 0.0f;
    if (t > 1.0f) t = 1.0f;
    V3 q = { a.x + ab.x * t, a.y + ab.y * t, a.z + ab.z * t };
    return q;
}

/* near = closest approach, far = farther endpoint; both drive the radial span */
static int bolt_range(V3 a, V3 b, V3 p, float* near_m, float* far_m) {
    V3 q = closest_on_segment(a, b, p);
    float dq = v3_dist(q, p);
    float da = v3_dist(a, p);
    float db = v3_dist(b, p);
    if (!isfinite(dq) || !isfinite(da) || !isfinite(db)) return -1;
    *near_m = dq;
    *far_m = da > db ? da : db;
    return 0;
}

/* onset delay: the nearest point of the bolt is heard first */
static int thunder_delay(float near_m, float* out) {
    if (near_m < 0.0f) return -1;
    *out = near_m / SOUND_MPS;
    return 0;
}

/* roll duration: radial extent of the segment divided by the speed of sound */
static int thunder_duration(float near_m, float far_m, float* out) {
    if (near_m < 0.0f || far_m < near_m) return -1;
    *out = (far_m - near_m) / SOUND_MPS;
    return 0;
}

/* absorption over a path: L(f, d) = A * (f/1kHz)^n * (d/1km) dB.
   high frequencies are absorbed first, so distant thunder loses its top. */
static float absorption_db(float freq_hz, float dist_m) {
    if (freq_hz <= 0.0f || dist_m < 0.0f) return -1.0f;
    return ABSORB_A * powf(freq_hz / 1000.0f, ABSORB_N) * (dist_m / 1000.0f);
}

/* cutoff where the path absorption reaches CUTOFF_LOSS_DB */
static int thunder_cutoff(float dist_m, float* out) {
    if (!(dist_m > 0.0f) || !isfinite(dist_m)) return -1;
    float f_khz = powf(CUTOFF_LOSS_DB / (ABSORB_A * (dist_m / 1000.0f)),
                       1.0f / ABSORB_N);
    float hz = f_khz * 1000.0f;
    if (hz < CUTOFF_MIN_HZ) hz = CUTOFF_MIN_HZ;
    if (hz > CUTOFF_MAX_HZ) hz = CUTOFF_MAX_HZ;
    *out = hz;
    return 0;
}

/* smoothing time constant.
   jitter bound:  a smoothed cutoff may move at most EPS_STEP of its value
                  on the first frame, 1-exp(-dt/tau) <= EPS_STEP, so
                  tau >= -dt / ln(1-EPS_STEP).
   lag bound:     cutoff sensitivity is 1/(n*d); at speed v the first-order
                  filter lags by tau * v/(n*d), kept <= EPS_LAG, so
                  tau <= EPS_LAG * n * d / v. */
static int thunder_tau(float dist_m, float speed_mps, float* out) {
    if (!(dist_m > 0.0f) || speed_mps < 0.0f) return -1;
    float tau_jitter = -FRAME_DT / logf(1.0f - EPS_STEP);
    float tau_lag = speed_mps > 1e-6f
        ? EPS_LAG * ABSORB_N * dist_m / speed_mps
        : TAU_MAX;
    float tau = tau_jitter < tau_lag ? tau_jitter : tau_lag;
    if (tau < TAU_MIN) tau = TAU_MIN;
    if (tau > TAU_MAX) tau = TAU_MAX;
    *out = tau;
    return 0;
}

/* one frame of a first-order smoother; the filter follows the smoothed value */
static float smooth_toward(float current, float target, float dt, float tau) {
    if (!(tau > 0.0f) || !(dt > 0.0f)) return target;
    float k = 1.0f - expf(-dt / tau);
    return current + (target - current) * k;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* scene: player at the origin; a vertical cloud-to-ground bolt 1.5 km away,
       from 0.8 km to 3.0 km altitude. The base is the closest point. */
    V3 player = { 0.0f, 0.0f, 0.0f };
    V3 bolt_a = { 1500.0f, 800.0f, 0.0f };
    V3 bolt_b = { 1500.0f, 3000.0f, 0.0f };

    float near_m = 0.0f, far_m = 0.0f;
    check("range_ok", bolt_range(bolt_a, bolt_b, player, &near_m, &far_m) == 0);
    check("near_is_base", fabsf(near_m - 1700.0f) < 1e-3f);
    check("far_is_top", fabsf(far_m - sqrtf(1500.0f*1500.0f + 3000.0f*3000.0f)) < 1e-2f);
    check("range_ordered", near_m <= far_m);

    float delay = 0.0f, duration = 0.0f, cutoff = 0.0f, tau = 0.0f;
    check("delay_ok", thunder_delay(near_m, &delay) == 0);
    check("duration_ok", thunder_duration(near_m, far_m, &duration) == 0);
    check("cutoff_ok", thunder_cutoff(near_m, &cutoff) == 0);
    check("tau_ok", thunder_tau(near_m, 5.0f, &tau) == 0);

    /* the three reported numbers, plus the smoothing constant */
    printf("delay_s=%.3f\n", delay);
    printf("duration_s=%.3f\n", duration);
    printf("cutoff_hz=%.0f\n", cutoff);
    printf("tau_s=%.3f\n", tau);

    /* published values must stay inside the required error bars */
    check("delay_error_under_0.1", fabsf(delay - 5.000f) < 0.1f);
    check("duration_error_under_0.3", fabsf(duration - 4.865f) < 0.3f);

    check("delay_is_distance_over_c",
          fabsf(delay - near_m / SOUND_MPS) < 1e-6f);
    check("duration_is_span_over_c",
          fabsf(duration - (far_m - near_m) / SOUND_MPS) < 1e-6f);

    /* a broadside bolt still rolls: its endpoints are off to the sides,
       but its radial span is shorter than a bolt pointing away */
    V3 side_a = { -1000.0f, 800.0f, 0.0f };
    V3 side_b = {  1000.0f, 800.0f, 0.0f };
    float n2 = 0.0f, f2 = 0.0f, d2 = 0.0f;
    bolt_range(side_a, side_b, player, &n2, &f2);
    thunder_duration(n2, f2, &d2);
    check("broadside_distance", fabsf(n2 - 800.0f) < 1e-3f);
    check("broadside_rolls", d2 > 0.0f);
    check("broadside_shorter_than_axial", d2 < duration);

    /* a bolt pointing away along the line of sight gives a long roll */
    V3 deep_a = { 1500.0f, 800.0f, 0.0f };
    V3 deep_b = { 6000.0f, 800.0f, 0.0f };
    float n3 = 0.0f, f3 = 0.0f, d3 = 0.0f;
    bolt_range(deep_a, deep_b, player, &n3, &f3);
    thunder_duration(n3, f3, &d3);
    check("axial_bolt_long_roll", d3 > duration);

    check("bad_delay", thunder_delay(-1.0f, &delay) == -1);
    check("bad_duration", thunder_duration(10.0f, 5.0f, &duration) == -1);
    check("bad_cutoff", thunder_cutoff(0.0f, &cutoff) == -1);
    check("bad_tau", thunder_tau(-1.0f, 5.0f, &tau) == -1);

    /* absorption: grows with frequency and with distance */
    check("absorption_grows_f",
          absorption_db(4000.0f, 2000.0f) > absorption_db(1000.0f, 2000.0f));
    check("absorption_grows_d",
          absorption_db(4000.0f, 4000.0f) > absorption_db(4000.0f, 2000.0f));
    check("absorption_at_cutoff_is_budget",
          fabsf(absorption_db(cutoff, near_m) - CUTOFF_LOSS_DB) < 0.5f);

    /* cutoff falls with distance, so far thunder is duller */
    float c_far = 0.0f;
    thunder_cutoff(10000.0f, &c_far);
    check("far_thunder_duller", c_far < cutoff);
    check("cutoff_clamped_high", thunder_cutoff(0.001f, &c_far) == 0 &&
                                 c_far <= CUTOFF_MAX_HZ);
    check("cutoff_clamped_low", thunder_cutoff(1e9f, &c_far) == 0 &&
                                c_far >= CUTOFF_MIN_HZ);

    /* tau: close range, the lag bound tightens it as speed rises */
    float tau_fast = 0.0f, tau_slow = 0.0f;
    thunder_tau(300.0f, 20.0f, &tau_fast);
    thunder_tau(300.0f, 2.0f, &tau_slow);
    check("tau_shrinks_with_speed", tau_fast < tau_slow);

    /* tau: at fixed speed it grows with distance until the jitter floor */
    float tau_d100 = 0.0f, tau_d400 = 0.0f;
    thunder_tau(100.0f, 20.0f, &tau_d100);
    thunder_tau(400.0f, 20.0f, &tau_d400);
    check("tau_grows_with_distance", tau_d400 > tau_d100);
    check("tau_far_is_jitter_limited",
          fabsf(tau - (-FRAME_DT / logf(1.0f - EPS_STEP))) < 1e-4f);
    check("tau_close_is_lag_limited",
          fabsf(tau_d100 - EPS_LAG * ABSORB_N * 100.0f / 20.0f) < 1e-4f);
    check("tau_bounded", tau >= TAU_MIN && tau <= TAU_MAX);

    /* smoothing: monotone approach, first step within the jitter budget */
    float v = 0.0f;
    check("smooth_converges", (v = smooth_toward(0.0f, 1.0f, FRAME_DT, tau)) > 0.0f);
    check("smooth_first_step_below_budget", v <= EPS_STEP + 1e-4f);
    for (int i = 0; i < 60 * 120; i++) v = smooth_toward(v, 1.0f, FRAME_DT, tau);
    check("smooth_reaches_target", fabsf(v - 1.0f) < 1e-4f);

    /* the smoothed cutoff keeps a jarring distance step inside the budget */
    float steady = 0.0f, smoothed_d = near_m;
    thunder_cutoff(near_m, &steady);
    float step_max = 0.0f;
    for (int i = 0; i < 60 * 10; i++) {
        float d = near_m + (i % 2 ? 25.0f : 0.0f); /* +-25 m frame-to-frame */
        smoothed_d = smooth_toward(smoothed_d, d, FRAME_DT, tau);
        float c = 0.0f;
        thunder_cutoff(smoothed_d, &c);
        float rel = fabsf(c - steady) / steady;
        if (rel > step_max) step_max = rel;
        steady = c;
    }
    check("smoothed_cutoff_stable", step_max < EPS_STEP * 2.0f);

    /* a player walking away: smoothed cutoff must not lag beyond EPS_LAG */
    float lag_max = 0.0f;
    smoothed_d = near_m;
    for (int i = 0; i < 60 * 20; i++) {
        float t = i * FRAME_DT;
        float true_d = near_m + 5.0f * t;
        smoothed_d = smooth_toward(smoothed_d, true_d, FRAME_DT, tau);
        float c_true = 0.0f, c_smooth = 0.0f;
        thunder_cutoff(true_d, &c_true);
        thunder_cutoff(smoothed_d, &c_smooth);
        float rel = fabsf(c_true - c_smooth) / c_true;
        if (rel > lag_max) lag_max = rel;
    }
    check("walking_lag_within_budget", lag_max <= EPS_LAG);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
