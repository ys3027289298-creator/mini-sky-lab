
/* scatter: Rayleigh and Mie phase functions with wavelength weights. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float r, g, b; } Rgb;

/* Rayleigh phase: 3/(16pi) * (1 + cos^2) */
static float rayleigh_phase(float cos_theta) {
    if (cos_theta < -1.0f) cos_theta = -1.0f;
    if (cos_theta > 1.0f) cos_theta = 1.0f;
    return (3.0f / (16.0f * M_PI)) * (1.0f + cos_theta * cos_theta);
}

/* Mie (Henyey-Greenstein) phase with asymmetry g */
static int mie_phase(float cos_theta, float g, float* out) {
    if (g < -0.99f || g > 0.99f) return -1;
    if (cos_theta < -1.0f) cos_theta = -1.0f;
    if (cos_theta > 1.0f) cos_theta = 1.0f;
    float denom = 1.0f + g * g - 2.0f * g * cos_theta;
    if (denom < 1e-6f) return -2;
    *out = (1.0f - g * g) / (4.0f * M_PI * powf(denom, 1.5f));
    return 0;
}

/* Rayleigh scattering coefficient scales as 1/lambda^4 */
static int rayleigh_coeff(float lambda_nm, float* out) {
    if (lambda_nm <= 0.0f) return -1;
    float ref = 550.0f;
    *out = powf(ref / lambda_nm, 4.0f);
    return 0;
}

/* Mie coefficient scales as 1/lambda, weaker dependence */
static int mie_coeff(float lambda_nm, float* out) {
    if (lambda_nm <= 0.0f) return -1;
    float ref = 550.0f;
    *out = powf(ref / lambda_nm, 1.0f);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* phase functions are normalized: integral over sphere is 1 */
    check("rayleigh_forward", rayleigh_phase(1.0f) > 0.0f);
    check("rayleigh_symmetric", fabsf(rayleigh_phase(0.5f) - rayleigh_phase(-0.5f)) < 1e-6f);
    check("rayleigh_min_at_90", rayleigh_phase(0.0f) < rayleigh_phase(1.0f));

    float m = 0.0f;
    check("mie_ok", mie_phase(1.0f, 0.7f, &m) == 0);
    check("mie_forward_peak", m > 0.0f);
    float back = 0.0f;
    mie_phase(-1.0f, 0.7f, &back);
    check("mie_forward_gt_back", m > back);

    float iso = 0.0f;
    mie_phase(0.5f, 0.0f, &iso);
    check("mie_isotropic", fabsf(iso - 1.0f / (4.0f * M_PI)) < 1e-5f);

    check("mie_bad_g", mie_phase(0.0f, 1.5f, &m) == -1);

    float kr = 0.0f;
    rayleigh_coeff(450.0f, &kr);
    float kr2 = 0.0f;
    rayleigh_coeff(650.0f, &kr2);
    check("blue_scatters_more", kr > kr2);
    check("rayleigh_ratio", fabsf(kr / kr2 - powf(650.0f / 450.0f, 4.0f)) < 1e-3f);

    float km1 = 0.0f, km2 = 0.0f;
    mie_coeff(450.0f, &km1);
    mie_coeff(650.0f, &km2);
    check("mie_weaker_dependence", (km1 / km2) < (kr / kr2));

    check("bad_lambda", rayleigh_coeff(0.0f, &kr) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
