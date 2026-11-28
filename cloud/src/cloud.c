
/* cloud: cross-dissolving cumulus and stratus density fields.

   Each cloud type's density field is modelled as a narrow-band process in the
   log-frequency domain: S(k; k0, sigma) is log-normal around the type's
   dominant spatial frequency k0. Cumulus cells are ~1/km, stratus sheets
   ~0.1/km, so k0 differs by 10x.

   During a transition with progress w, the local expected scale is
   k*(w) = exp((1-w) log k_cu + w log k_st) in log-frequency (geometric) space.
   Anything in the field finer than NOISE_FACTOR * k*(w) is "noise": detail
   that no cloud of the current type should have.

   Three interpolators:
     direct  : P(k) = (1-w)^2 S_cu + w^2 S_st          -- two frequencies superposed
     lp      : P(k) * H(k), H = 1/(1+(k/k_g)^(2*ORDER)) -- low-pass first, k_g geometric mean
     rescale : P(k) = S(k; k*(w))                       -- one field whose scale slides

   The analytic rms of the part above x*k0 for a bare log-normal band is
   sqrt(erfc(log x / (sigma sqrt 2)) / 2), which the integration is checked
   against. */

#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define K_CUMULUS 1.0f     /* cycles per km */
#define K_STRATUS 0.1f     /* cycles per km */
#define LOG_SIGMA 0.35f    /* bandwidth in log frequency */
#define NOISE_FACTOR 2.0f  /* finer than 2x local scale counts as noise */
#define LP_ORDER 2         /* Butterworth order of the pre-interpolation low-pass */

/* log-normal band, normalized to unit power: integral S(k) dk = 1 */
static float band_psd(float k, float k0) {
    if (k <= 0.0f || k0 <= 0.0f) return 0.0f;
    float l = logf(k / k0);
    return expf(-(l * l) / (2.0f * LOG_SIGMA * LOG_SIGMA)) /
           (k * LOG_SIGMA * sqrtf(2.0f * M_PI));
}

/* geometric mean of the two dominant frequencies */
static float geometric_mean(float a, float b) {
    if (a <= 0.0f || b <= 0.0f) return -1.0f;
    return sqrtf(a * b);
}

/* frequency ratio, larger over smaller; the "can we interpolate directly" test */
static int frequency_ratio(float ku, float ks, float* out) {
    if (ku <= 0.0f || ks <= 0.0f) return -1;
    *out = ku > ks ? ku / ks : ks / ku;
    return 0;
}

/* two fields may be cross-faded directly only if their bands overlap enough;
   otherwise the fine one aliases into the coarse one as speckle */
static int can_interpolate_directly(float ku, float ks, float threshold) {
    float r = 0.0f;
    if (threshold <= 1.0f) return -1;
    if (frequency_ratio(ku, ks, &r) != 0) return -1;
    return r <= threshold ? 1 : 0;
}

/* pre-interpolation low-pass cutoff: geometric mean of the two scales.
   Order n Butterworth; pow with integer exponent keeps this portable. */
static float lowpass_gain(float k, float kc, int order) {
    if (k <= 0.0f || kc <= 0.0f || order <= 0) return 0.0f;
    float r = k / kc;
    float rn = 1.0f;
    for (int i = 0; i < 2 * order; i++) rn *= r;
    return 1.0f / (1.0f + rn);
}

/* local dominant scale at transition progress w, geometric interpolation */
static float transition_scale(float ku, float ks, float w) {
    return expf((1.0f - w) * logf(ku) + w * logf(ks));
}

typedef enum { INTERP_DIRECT, INTERP_LOWPASS, INTERP_RESCALE } Interp;

static float transition_psd(Interp mode, float k, float ku, float ks, float w,
                            float kc) {
    if (w < 0.0f) w = 0.0f;
    if (w > 1.0f) w = 1.0f;
    float mixed = (1.0f - w) * (1.0f - w) * band_psd(k, ku) +
                  w * w * band_psd(k, ks);
    switch (mode) {
        case INTERP_DIRECT:  return mixed;
        case INTERP_LOWPASS: return mixed * lowpass_gain(k, kc, LP_ORDER);
        case INTERP_RESCALE: return band_psd(k, transition_scale(ku, ks, w));
    }
    return 0.0f;
}

/* integrate in log-frequency: dk = k dlogk */
#define INT_LO 1e-3f
#define INT_HI 1e3f
#define INT_N 3000

typedef struct { float noise, inband, total; } BandStats;

/* noise = rms of the part finer than NOISE_FACTOR * k*(w) relative to the
   total rms of the field; inband = rms of the part at or coarser than that */
static int transition_stats(BandStats* out, Interp mode, float ku, float ks,
                            float w, float kc, float noise_factor) {
    if (noise_factor <= 0.0f) return -1;
    float kcut = noise_factor * transition_scale(ku, ks, w);
    float dlog = (logf(INT_HI) - logf(INT_LO)) / (float)INT_N;
    float et = 0.0f, eo = 0.0f;
    for (int i = 0; i < INT_N; i++) {
        float l = logf(INT_LO) + ((float)i + 0.5f) * dlog;
        float k = expf(l);
        float s = transition_psd(mode, k, ku, ks, w, kc) * k * dlog;
        et += s;
        if (k > kcut) eo += s;
    }
    if (et <= 0.0f) return -2;
    out->total = sqrtf(et);
    out->noise = sqrtf(eo / et);
    out->inband = sqrtf(et - eo);
    return 0;
}

/* closed form for a log-normal band: rms amplitude of the part above x*k0.
   power fraction above the cutoff is erfc(log x / (sigma sqrt 2)) / 2, the
   reported noise is its square root. used to validate the integration */
static float noise_amplitude_analytic(float x, float sigma) {
    if (x <= 0.0f || sigma <= 0.0f) return -1.0f;
    return sqrtf(0.5f * erfcf(logf(x) / (sigma * sqrtf(2.0f))));
}

/* integrate a noise fraction over the whole transition, w in [0,1] */
static int transition_noise(Interp mode, float ku, float ks, float kc,
                            float noise_factor, float* mean, float* peak) {
    if (mean == NULL || peak == NULL) return -1;
    const int steps = 200;
    float sum = 0.0f, mx = 0.0f;
    for (int i = 0; i <= steps; i++) {
        BandStats b;
        float w = (float)i / (float)steps;
        if (transition_stats(&b, mode, ku, ks, w, kc, noise_factor) != 0) return -2;
        sum += b.noise;
        if (b.noise > mx) mx = b.noise;
    }
    *mean = sum / (float)(steps + 1);
    *peak = mx;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float ratio = 0.0f;
    check("ratio_ok", frequency_ratio(K_CUMULUS, K_STRATUS, &ratio) == 0);
    check("ratio_is_ten", fabsf(ratio - 10.0f) < 1e-5f);
    check("ratio_symmetric", frequency_ratio(K_STRATUS, K_CUMULUS, &ratio) == 0 &&
                             fabsf(ratio - 10.0f) < 1e-5f);
    check("bad_ratio", frequency_ratio(0.0f, K_STRATUS, &ratio) == -1);

    float kc = geometric_mean(K_CUMULUS, K_STRATUS);
    check("cutoff_is_geometric_mean", fabsf(kc - sqrtf(K_CUMULUS * K_STRATUS)) < 1e-6f);
    check("cutoff_between", kc > K_STRATUS && kc < K_CUMULUS);
    check("cutoff_bad", geometric_mean(-1.0f, K_STRATUS) < 0.0f);

    /* ratio 10 is well over a 2x band-overlap threshold */
    check("direct_refused_at_10x", can_interpolate_directly(K_CUMULUS, K_STRATUS, 2.0f) == 0);
    check("direct_allowed_near", can_interpolate_directly(1.0f, 0.8f, 2.0f) == 1);
    check("bad_threshold", can_interpolate_directly(K_CUMULUS, K_STRATUS, 0.5f) == -1);

    check("lowpass_passes_dc", fabsf(lowpass_gain(1e-4f, kc, LP_ORDER) - 1.0f) < 1e-3f);
    check("lowpass_cutoff_half", fabsf(lowpass_gain(kc, kc, LP_ORDER) - 0.5f) < 1e-5f);
    check("lowpass_stops_cumulus", lowpass_gain(K_CUMULUS, kc, LP_ORDER) < 0.1f);
    check("lowpass_order_matters",
          lowpass_gain(2.0f, kc, 1) > lowpass_gain(2.0f, kc, 4));

    check("scale_starts_cumulus", fabsf(transition_scale(K_CUMULUS, K_STRATUS, 0.0f) - K_CUMULUS) < 1e-6f);
    check("scale_ends_stratus", fabsf(transition_scale(K_CUMULUS, K_STRATUS, 1.0f) - K_STRATUS) < 1e-6f);
    check("scale_midpoint_geometric",
          fabsf(transition_scale(K_CUMULUS, K_STRATUS, 0.5f) - kc) < 1e-6f);
    check("scale_monotone",
          transition_scale(K_CUMULUS, K_STRATUS, 0.6f) <
          transition_scale(K_CUMULUS, K_STRATUS, 0.4f));

    /* the numerical integrator must reproduce the closed form */
    float xs[3] = { 2.0f, 5.0f, 10.0f };
    for (int i = 0; i < 3; i++) {
        BandStats b;
        transition_stats(&b, INTERP_RESCALE, K_CUMULUS, K_CUMULUS, 0.0f, kc, xs[i]);
        float an = noise_amplitude_analytic(xs[i], LOG_SIGMA);
        char name[48];
        snprintf(name, sizeof(name), "integrator_matches_analytic_%.0f", xs[i]);
        check(name, fabsf(b.noise - an) < 5e-3f);
    }

    float mean_d = 0.0f, peak_d = 0.0f;
    float mean_l = 0.0f, peak_l = 0.0f;
    float mean_r = 0.0f, peak_r = 0.0f;
    transition_noise(INTERP_DIRECT,  K_CUMULUS, K_STRATUS, kc, NOISE_FACTOR, &mean_d, &peak_d);
    transition_noise(INTERP_LOWPASS, K_CUMULUS, K_STRATUS, kc, NOISE_FACTOR, &mean_l, &peak_l);
    transition_noise(INTERP_RESCALE, K_CUMULUS, K_STRATUS, kc, NOISE_FACTOR, &mean_r, &peak_r);

    BandStats ref;
    transition_stats(&ref, INTERP_RESCALE, K_CUMULUS, K_STRATUS, 0.0f, kc, NOISE_FACTOR);
    float natural = ref.noise;

    check("direct_is_noisy", mean_d > 2.0f * natural);
    check("lowpass_quieter_than_direct", mean_l < mean_d);
    check("lowpass_quieter_than_natural", mean_l < natural);
    check("rescale_close_to_natural", fabsf(mean_r - natural) < 0.02f);
    check("rescale_beats_direct", mean_r < mean_d);

    /* the low-pass reaches its low noise by throwing detail away; the
       continuously rescaled field keeps full detail at every w */
    BandStats mid_l, mid_r;
    transition_stats(&mid_l, INTERP_LOWPASS, K_CUMULUS, K_STRATUS, 0.5f, kc, NOISE_FACTOR);
    transition_stats(&mid_r, INTERP_RESCALE, K_CUMULUS, K_STRATUS, 0.5f, kc, NOISE_FACTOR);
    check("lowpass_loses_detail", mid_l.inband < 0.6f);
    check("rescale_keeps_detail", mid_r.inband > 0.9f);
    check("rescale_detail_beats_lowpass", mid_r.inband > 1.5f * mid_l.inband);

    printf("k_cumulus=%.4f k_stratus=%.4f ratio=%.2f\n",
           K_CUMULUS, K_STRATUS, ratio);
    printf("k_geometric_mean=%.4f cycles_per_km (wavelength %.2f km)\n",
           kc, 1.0f / kc);
    printf("lowpass_order=%d lowpass_gain_at_cumulus=%.4f\n",
           LP_ORDER, lowpass_gain(K_CUMULUS, kc, LP_ORDER));
    printf("noise_factor=%.1f natural_noise=%.4f\n", NOISE_FACTOR, natural);
    printf("direct  mean_noise=%.4f peak_noise=%.4f\n", mean_d, peak_d);
    printf("lowpass mean_noise=%.4f peak_noise=%.4f\n", mean_l, peak_l);
    printf("rescale mean_noise=%.4f peak_noise=%.4f\n", mean_r, peak_r);
    printf("direct/noise_ratio=%.3f (%.2f dB)\n",
           mean_d / natural, 20.0f * log10f(mean_d / natural));
    printf("lowpass/noise_ratio=%.3f (%.2f dB)\n",
           mean_l / natural, 20.0f * log10f(mean_l / natural));
    printf("rescale/noise_ratio=%.3f (%.2f dB)\n",
           mean_r / natural, 20.0f * log10f(mean_r / natural));
    printf("direct_vs_rescale=%.3f (%.2f dB)\n",
           mean_d / mean_r, 20.0f * log10f(mean_d / mean_r));

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
