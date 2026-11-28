
/* lightning: how far a flash lights the cloud around its channel.
 *
 * Cloud is a strongly scattering medium, so the mean free path sets the
 * ceiling on the lit region. For water droplets the extinction coefficient
 * is sigma = 3*LWC / (2*rho_w*re), so
 *
 *     mean free path  mfp = 2*rho_w*re / (3*LWC) = C / LWC
 *
 * i.e. inversely proportional to liquid water content. With re = 10 um and
 * rho_w = 1000 kg/m^3, C = 6.67 m*(g/m^3): one gram per cubic metre of
 * cloud water puts the mean free path at 6.7 m.
 *
 * Lit radius is one mean free path (the bright core); along any ray the
 * brightness is exp(-d/mfp), so it falls to one tenth at ln(10) mean free
 * paths. High water content = small radius, concentrated glow; low water
 * content = large radius, diffuse glow.
 */
#include <stdio.h>
#include <string.h>
#include <math.h>

#define LD_LN10 2.302585093f
/* 2*rho_w*re/3 with re = 10 um, then converted so LWC is in g/m^3 */
#define LD_MFP_C 6.6667f

/* design tiers, g/m^3 */
#define LD_LWC_THIN   0.3f
#define LD_LWC_MID    1.0f
#define LD_LWC_THICK  2.5f

/* fraction of the first stroke's light still in the cloud when the second
   stroke fires (afterglow at a typical 60-100 ms interstroke gap) */
#define LD_RETAINED 0.5f

/* mean free path of visible light in cloud, metres */
static int mean_free_path(float lwc, float* out) {
    if (!(lwc > 0.0f)) return -1;
    *out = LD_MFP_C / lwc;
    return 0;
}

/* extinction coefficient, 1/m */
static int extinction(float lwc, float* out) {
    float mfp = 0.0f;
    int e = mean_free_path(lwc, &mfp);
    if (e != 0) return e;
    *out = 1.0f / mfp;
    return 0;
}

/* lit radius: one mean free path */
static int lit_radius(float lwc, float* out) { return mean_free_path(lwc, out); }

/* distance along a ray at which brightness drops to one tenth */
static int tenth_distance(float lwc, float* out) {
    float mfp = 0.0f;
    int e = mean_free_path(lwc, &mfp);
    if (e != 0) return e;
    *out = LD_LN10 * mfp;
    return 0;
}

/* brightness relative to the channel, exp(-d/mfp) */
static int brightness_at(float lwc, float d, float* out) {
    float mfp = 0.0f;
    int e = mean_free_path(lwc, &mfp);
    if (e != 0) return e;
    if (d < 0.0f) return -2;
    *out = expf(-d / mfp);
    return 0;
}

/* Apparent strength of a second stroke relative to the first.
   The first stroke leaves the cloud glowing; the second adds its light on
   top of that background. A compressive response f(x) = x/(1+x) turns the
   raised background into reduced apparent increment:
       gain = [f(1+retained) - f(retained)] / f(1)
   With half the first flash's light still in the cloud this is 0.53. */
static int second_strike_gain(float retained, float* out) {
    if (!(retained >= 0.0f) || retained >= 1.0f) return -1;
    float f1 = 1.0f / (1.0f + 1.0f);
    float f_hi = (1.0f + retained) / (2.0f + retained);
    float f_lo = retained / (1.0f + retained);
    *out = (f_hi - f_lo) / f1;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static void report(const char* tier, float lwc) {
    float r = 0.0f, d10 = 0.0f, gain = 0.0f;
    lit_radius(lwc, &r);
    tenth_distance(lwc, &d10);
    second_strike_gain(LD_RETAINED, &gain);
    printf("%s lwc=%.2f radius_m=%.2f tenth_m=%.2f second=%.2f\n",
           tier, lwc, r, d10, gain);
}

int main(void) {
    float mfp = 0.0f, ext = 0.0f;
    check("mfp_ok", mean_free_path(LD_LWC_MID, &mfp) == 0);
    check("mfp_constant", fabsf(mfp - LD_MFP_C) < 1e-4f);
    check("mfp_inverse_lwc", fabsf(mfp * LD_LWC_MID - LD_MFP_C) < 1e-4f);
    check("mfp_bad_lwc", mean_free_path(0.0f, &mfp) == -1);
    check("mfp_negative_lwc", mean_free_path(-1.0f, &mfp) == -1);

    check("ext_ok", extinction(LD_LWC_MID, &ext) == 0);
    check("ext_is_inverse_mfp", fabsf(ext * LD_MFP_C - 1.0f) < 1e-4f);

    float rt = 0.0f, rm = 0.0f, rk = 0.0f;
    lit_radius(LD_LWC_THIN, &rt);
    lit_radius(LD_LWC_MID, &rm);
    lit_radius(LD_LWC_THICK, &rk);
    check("radius_thin_largest", rt > rm && rm > rk);
    check("radius_thick_positive", rk > 0.0f);

    float d_t = 0.0f, d_m = 0.0f, d_k = 0.0f;
    check("tenth_ok", tenth_distance(LD_LWC_MID, &d_m) == 0);
    tenth_distance(LD_LWC_THIN, &d_t);
    tenth_distance(LD_LWC_THICK, &d_k);
    check("tenth_is_ln10_mfp", fabsf(d_m - LD_LN10 * rm) < 1e-4f);
    check("tenth_thicker_shorter", d_k < d_m && d_m < d_t);

    float b = 0.0f;
    brightness_at(LD_LWC_MID, 0.0f, &b);
    check("brightness_full_at_channel", fabsf(b - 1.0f) < 1e-6f);
    brightness_at(LD_LWC_MID, d_m, &b);
    check("brightness_one_tenth_at_d10", fabsf(b - 0.1f) < 1e-4f);
    float b_near = 0.0f, b_far = 0.0f;
    brightness_at(LD_LWC_MID, rm, &b_near);
    brightness_at(LD_LWC_MID, d_m, &b_far);
    check("brightness_falls", b_far < b_near);
    check("brightness_bad_dist", brightness_at(LD_LWC_MID, -1.0f, &b) == -2);
    check("brightness_bad_lwc", brightness_at(0.0f, 1.0f, &b) == -1);

    /* dense cloud: same peak brightness packed into less space */
    float b_thin = 0.0f, b_thick = 0.0f;
    brightness_at(LD_LWC_THIN, 5.0f, &b_thin);
    brightness_at(LD_LWC_THICK, 5.0f, &b_thick);
    check("thick_falls_faster", b_thick < b_thin);

    float g0 = 0.0f, g_half = 0.0f, g_hi = 0.0f;
    check("gain_no_afterglow", second_strike_gain(0.0f, &g0) == 0);
    second_strike_gain(0.5f, &g_half);
    second_strike_gain(0.8f, &g_hi);
    check("gain_first_is_full", fabsf(g0 - 1.0f) < 1e-5f);
    check("gain_second_dimmer", g_half < 0.9f);
    check("gain_more_afterglow_dimmer", g_hi < g_half);
    check("gain_positive", g_half > 0.0f);
    check("gain_bad_retained", second_strike_gain(1.0f, &g_half) == -1);

    report("thin", LD_LWC_THIN);
    report("mid", LD_LWC_MID);
    report("thick", LD_LWC_THICK);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
