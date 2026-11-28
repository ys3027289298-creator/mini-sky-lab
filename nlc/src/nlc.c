
/* nlc: noctilucent cloud render parameters, derived from Mie scattering
   and mesospheric frost-point physics. Self-testing: run `make test`.

   The numeric constants below are produced by tools/nlc_derive.py
   (full Mie + CIE colorimetry + Murphy-Koop frost point), not fitted:
     - electric-blue sRGB is the r=40 nm ice-grain scatter color,
       deltaE00 ~= 25.4 against white (eye gate is 5), so the blue is
       naked-eye distinguishable;
     - the cloud band is fixed at 82-86 km (mesopause, ~83 km);
     - it is enabled only at high latitude in local summer and only when
       the mesopause is at or below the 150 K frost threshold. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float r, g, b; } Rgb;

/* Design parameters produced by the derivation pipeline. */
#define NLC_ALTITUDE_M        83000.0f
#define NLC_ALT_MIN_M         82000.0f
#define NLC_ALT_MAX_M         86000.0f
#define NLC_TEMP_THRESHOLD_K  150.0f
#define NLC_LAT_THRESHOLD_DEG 60.0f

/* Electric blue: r=40 nm (d=80 nm) ice grain, 5778 K sunlight through the
   Mie spectrum, Bradford-adapted to D65 and encoded to sRGB (0-1). */
static const Rgb NLC_ELECTRIC_BLUE = { 0.588f, 0.801f, 1.000f}; /* #96ccff */
/* White reference swatch the blue is compared against. */
static const Rgb NLC_WHITE_REF     = { 0.798f, 0.798f, 0.798f}; /* #cbcbcb */
/* CIEDE2000 distance between them, from the derivation (eye gate = 5). */
#define NLC_BLUE_DE00          25.41f
#define NLC_EYE_GATE_DE00      5.0f

/* Three particle-size bins: the color shift (deltaE00 vs white) weakens
   slightly with size as the grains leave the Rayleigh lambda^-4 regime. */
typedef struct {
    const char *name;
    float radius_nm;
    float x_at_450;        /* Mie size parameter 2*pi*r/lambda */
    float blue_red_ratio;  /* C_sca(450)/C_sca(650) */
    float delta_e00;       /* chromaticity distance from white */
} NlcSizeBin;

static const NlcSizeBin NLC_BINS[3] = {
    {"small",  20.0f, 0.279f, 4.335f, 25.59f},
    {"medium", 40.0f, 0.559f, 4.262f, 25.41f},
    {"large",  70.0f, 0.977f, 3.910f, 24.42f},
};

/* Mie size parameter x = 2*pi*r/lambda (r and lambda in the same units). */
static int mie_size_param(float radius, float lambda, float *out) {
    if (radius <= 0.0f || lambda <= 0.0f) return -1;
    *out = 2.0f * M_PI * radius / lambda;
    return 0;
}

/* Summer high-latitude mesopause model (K): 150 K at 60 deg, cooling to
   130 K over the pole. T(lat) = 190 - (2/3) * lat. */
static float mesopause_temperature(float latitude_deg) {
    return 190.0f - (2.0f / 3.0f) * latitude_deg;
}

/* Occurrence gate: high latitude, local summer, mesopause cold enough.
   Temperature condition is evaluated against the frost-point threshold. */
static int nlc_enabled(float latitude_deg, int is_local_summer,
                       float mesopause_temp_k) {
    if (latitude_deg < NLC_LAT_THRESHOLD_DEG) return 0;
    if (!is_local_summer) return 0;
    if (mesopause_temp_k > NLC_TEMP_THRESHOLD_K) return 0;
    return 1;
}

/* sRGB relative luminance (Rec. 709) for the naked-eye color gate. */
static float relative_luminance(Rgb c) {
    return 0.2126f * c.r + 0.7152f * c.g + 0.0722f * c.b;
}

static int failures = 0;
static void check(const char *name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* size parameter: x = 2*pi*r/lambda; r=40 nm at 450 nm -> ~0.559 */
    float x = 0.0f;
    check("mie_x_ok", mie_size_param(40.0f, 450.0f, &x) == 0);
    check("mie_x_value", fabsf(x - NLC_BINS[1].x_at_450) < 1e-2f);
    check("mie_x_order1", x > 0.3f && x < 1.0f); /* near visible wavelength */
    check("mie_bad_input", mie_size_param(0.0f, 450.0f, &x) == -1);

    /* wavelength selectivity: blue is preferentially scattered in every bin,
       and approaches the Rayleigh lambda^-4 ratio (4.35) for small grains. */
    float rayleigh4 = powf(650.0f / 450.0f, 4.0f);
    check("all_bins_bluer",
          NLC_BINS[0].blue_red_ratio > 1.0f &&
          NLC_BINS[1].blue_red_ratio > 1.0f &&
          NLC_BINS[2].blue_red_ratio > 1.0f);
    check("small_bin_near_rayleigh",
          fabsf(NLC_BINS[0].blue_red_ratio - rayleigh4) < 0.05f);
    check("selectivity_weakens_with_size",
          NLC_BINS[0].blue_red_ratio > NLC_BINS[2].blue_red_ratio);

    /* color gate: every bin is farther from white than the eye threshold,
       so the electric-blue choice passes the naked-eye test. */
    check("all_bins_pass_eye_gate",
          NLC_BINS[0].delta_e00 >= NLC_EYE_GATE_DE00 &&
          NLC_BINS[1].delta_e00 >= NLC_EYE_GATE_DE00 &&
          NLC_BINS[2].delta_e00 >= NLC_EYE_GATE_DE00);
    check("design_blue_passes_gate",
          NLC_BLUE_DE00 >= NLC_EYE_GATE_DE00);
    check("blue_is_bluer_than_white",
          NLC_ELECTRIC_BLUE.b > NLC_WHITE_REF.b &&
          NLC_ELECTRIC_BLUE.r < NLC_WHITE_REF.r);

    /* fixed altitude band inside the mesosphere */
    check("altitude_band",
          NLC_ALT_MIN_M < NLC_ALTITUDE_M && NLC_ALTITUDE_M < NLC_ALT_MAX_M);
    check("altitude_is_mesospheric", NLC_ALT_MIN_M >= 80000.0f);

    /* temperature-latitude relation and the occurrence gate */
    check("temp_at_60", fabsf(mesopause_temperature(60.0f) - 150.0f) < 1e-3f);
    check("temp_at_pole", fabsf(mesopause_temperature(90.0f) - 130.0f) < 1e-3f);
    check("colder_toward_pole",
          mesopause_temperature(90.0f) < mesopause_temperature(60.0f));

    check("gate_polar_summer_cold",
          nlc_enabled(70.0f, 1, 140.0f) == 1);
    check("gate_midlat_blocked",
          nlc_enabled(45.0f, 1, 140.0f) == 0);
    check("gate_winter_blocked",
          nlc_enabled(70.0f, 0, 140.0f) == 0);
    check("gate_too_warm_blocked",
          nlc_enabled(70.0f, 1, 160.0f) == 0);
    check("gate_at_threshold_allowed",
          nlc_enabled(60.0f, 1, NLC_TEMP_THRESHOLD_K) == 1);

    /* luminance sanity: both swatches are bright, blue is chromatic not dark */
    check("blue_visible", relative_luminance(NLC_ELECTRIC_BLUE) > 0.3f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
