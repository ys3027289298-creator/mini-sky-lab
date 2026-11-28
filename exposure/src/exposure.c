
/* exposure: split sky/ground exposure, seam visibility, transition banding. */
#include <stdio.h>
#include <math.h>

/* photometric anchors, cd/m^2 */
#define L_ZENITH_NOON   8000.0f   /* clear-sky zenith, midday */
#define L_HORIZON_NOON  20000.0f  /* clear sky just above the horizon */
#define L_NEAR_SUN_SET  2.0e5f    /* aureole near the sun at sunset */
#define L_ZENITH_SET    200.0f    /* zenith after sunset */
#define L_GROUND_SUN    6000.0f   /* sunlit terrain, albedo ~0.2 */
#define L_JUNCTION_SET  1500.0f   /* horizon sky at sunset, away from sun */

#define DISPLAY_RANGE   100.0f    /* ~2 orders of magnitude */
#define WEBER           0.02f     /* just-noticeable relative step at an edge */
#define BAND_PX         32        /* pixels across the horizon blend band */
#define SKY_EXPOSURE_EV 2.0f      /* offset actually applied to the sky */

/* Reinhard tone curve on exposure-scaled luminance */
static float tone(float v) { return v / (1.0f + v); }

/* CIE L* (perceptual lightness) from display-relative luminance */
static float lstar(float y) {
    float e = 216.0f / 24389.0f, k = 24389.0f / 27.0f;
    return y > e ? 116.0f * powf(y, 1.0f / 3.0f) - 16.0f : k * y;
}

/* inverse of lstar; in an engine this is the extra LUT lookup */
static float lstar_inv(float l) {
    float k = 24389.0f / 27.0f;
    if (l > 8.0f) { float f = (l + 16.0f) / 116.0f; return f * f * f; }
    return l / k;
}

/* largest sky/ground exposure offset whose seam stays under one Weber step:
   tone(v*2^d) - tone(v) = weber*tone(v), solved for d in EV */
static float exposure_delta_max(float v, float weber) {
    if (v <= 0.0f || weber <= 0.0f || v * weber >= 1.0f) return -1.0f;
    return log2f((1.0f + weber) / (1.0f - v * weber));
}

/* adjacent perceptual steps across a blend band from y0 to y1, n pixels.
   perceptual=0: lerp display output; perceptual=1: lerp L* via inverse LUT.
   returns the steepest step (in L*, ~1 JND per unit), sets min_out. */
static float band_steps(float y0, float y1, int n, int perceptual, float* min_out) {
    if (n < 2 || y0 < 0.0f || y1 < 0.0f) return -1.0f;
    float l0 = lstar(y0), l1 = lstar(y1);
    float worst = 0.0f, best = 1e30f, prev = l0;
    for (int i = 1; i < n; i++) {
        float t = (float)i / (float)(n - 1);
        float y = perceptual ? lstar_inv(l0 + (l1 - l0) * t)
                             : y0 + (y1 - y0) * t;
        float step = fabsf(lstar(y) - prev);
        if (step > worst) worst = step;
        if (step < best) best = step;
        prev = lstar(y);
    }
    *min_out = best;
    return worst;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float ratio_junction  = L_HORIZON_NOON / L_GROUND_SUN;
    float ratio_highlight = L_NEAR_SUN_SET / L_GROUND_SUN;
    float sky_span        = L_NEAR_SUN_SET / L_ZENITH_SET;

    /* ground exposure puts sunlit terrain at mid-gray (v = 1) */
    float v_junction = L_JUNCTION_SET / L_GROUND_SUN;
    float d_max = exposure_delta_max(v_junction, WEBER);

    float y0 = tone(v_junction);
    float y1 = tone(v_junction * powf(2.0f, SKY_EXPOSURE_EV));
    float lin_min = 0.0f, per_min = 0.0f;
    float lin_max = band_steps(y0, y1, BAND_PX, 0, &lin_min);
    float per_max = band_steps(y0, y1, BAND_PX, 1, &per_min);

    printf("sky_ground_ratio=%.2f\n", ratio_junction);
    printf("sky_highlight_ground_ratio=%.1f\n", ratio_highlight);
    printf("sky_span_orders=%.1f\n", log10f(sky_span));
    printf("display_orders=%.1f\n", log10f(DISPLAY_RANGE));
    printf("exposure_delta_max_ev=%.3f\n", d_max);
    printf("sky_exposure_applied_ev=%.1f\n", SKY_EXPOSURE_EV);
    printf("band_linear_max_jnd=%.2f\n", lin_max);
    printf("band_perceptual_max_jnd=%.2f\n", per_max);
    printf("band_linear_uniformity=%.2f\n", lin_max / lin_min);
    printf("band_perceptual_uniformity=%.2f\n", per_max / per_min);

    check("junction_ratio_few_x", ratio_junction > 2.0f && ratio_junction < 5.0f);
    check("highlight_ratio_tens", ratio_highlight > 10.0f && ratio_highlight < 100.0f);
    check("sky_span_exceeds_display", log10f(sky_span) > log10f(DISPLAY_RANGE));

    check("delta_max_positive", d_max > 0.0f);
    check("delta_max_tiny", d_max < 0.05f);
    check("delta_max_matches_tone",
          fabsf(tone(v_junction * powf(2.0f, d_max)) - tone(v_junction)
                - WEBER * tone(v_junction)) < 1e-4f);
    check("applied_far_over_limit", SKY_EXPOSURE_EV > 10.0f * d_max);
    check("bad_delta_args", exposure_delta_max(-1.0f, WEBER) < 0.0f);

    check("lstar_roundtrip",
          fabsf(lstar(lstar_inv(50.0f)) - 50.0f) < 1e-3f);
    check("linear_bands_visible", lin_max > 1.0f);
    check("perceptual_bands_hidden", per_max > 0.0f && per_max < 1.0f);
    check("linear_less_uniform", lin_max / lin_min > 1.5f);
    check("perceptual_uniform", per_max / per_min < 1.01f);
    check("bad_band_args", band_steps(-1.0f, 1.0f, BAND_PX, 0, &lin_min) < 0.0f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
