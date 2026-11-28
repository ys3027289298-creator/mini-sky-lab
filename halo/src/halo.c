
/* halo: 22-degree ice halo -- minimum-deviation radius, tumbling spread,
   the sharp-inside/soft-outside profile, and spectral hue shift. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define D2R (M_PI / 180.0f)

/* Hexagonal prism: 60 deg between the two adjacent refracting faces. */
static const float APEX_DEG = 60.0f;

/* Cauchy n(lambda) for ice, lambda in nm. Anchored near n = 1.31 in the
   visible; the stand-in for a full Sellmeier fit. */
static float ice_index(float lambda_nm) {
    float um = lambda_nm / 1000.0f;
    return 1.30054f + 0.003017f / (um * um);
}

/* Deviation through a prism of apex angle A at incidence i (all radians).
   Returns -1 if the ray is internally reflected at the second face. */
static int prism_deviation(float i, float n, float apex, float* out) {
    float s = sinf(i) / n;
    if (s < -1.0f || s > 1.0f) return -1;
    float r = asinf(s);
    float r2 = apex - r;                 /* exit-face internal angle */
    float s2 = n * sinf(r2);
    if (s2 < -1.0f || s2 > 1.0f) return -2;  /* total internal reflection */
    *out = i + asinf(s2) - apex;
    return 0;
}

/* Minimum deviation and the incidence that achieves it.
   dD/di = 0 gives the symmetric path: i = asin(n sin(A/2)), D = 2i - A. */
static int min_deviation(float n, float apex, float* dmin, float* imin) {
    if (n <= 1.0f || apex <= 0.0f || apex >= M_PI) return -1;
    float i = asinf(n * sinf(apex / 2.0f));
    *imin = i;
    *dmin = 2.0f * i - apex;
    return 0;
}

/* Curvature d2D/di2 at the minimum (1/rad).
   At the symmetric path r = r2 = A/2 and i = e, so differentiating
   D(i) = i + e(i) - A twice at that point gives
   D'' = 2 tan(i)(n^2 - 1) / (n^2 cos^2(A/2)). */
static int curvature_at_min(float n, float apex, float* out) {
    float d, i;
    if (min_deviation(n, apex, &d, &i) != 0) return -1;
    float c = cosf(apex / 2.0f);
    *out = 2.0f * tanf(i) * (n * n - 1.0f) / (n * n * c * c);
    return 0;
}

/* Half-width of the ring for a tumbling spread of incidence angles.
   dD = 1/2 * |D''| * sigma^2; one-sided because the minimum is a floor:
   the tumbling can only push deviation up, never below the minimum. */
static float tumble_halfwidth(float curvature, float sigma) {
    return 0.5f * fabsf(curvature) * sigma * sigma;
}

/* CDF of the isotropic-tumble radius distribution, for inverse sampling.
   The density of D near a smooth minimum behaves like 1/sqrt(D - Dmin),
   so the CDF is sqrt((D - Rin) / (Rout - Rin)). This is what makes the
   inner edge sharp: a sqrt CDF puts finite probability density AT the edge,
   unlike a Gaussian ring whose tails are symmetric. */
static int halo_sample_radius(float u, float rin, float rout, float* radius) {
    if (u < 0.0f || u > 1.0f || rout < rin) return -1;
    *radius = rin + (rout - rin) * u * u;
    return 0;
}

/* Wavelength -> RGB (Bruton's piecewise fit) and its hue in degrees. */
static void wavelength_rgb(float lambda_nm, float* r, float* g, float* b) {
    float R = 0.0f, G = 0.0f, B = 0.0f, l = lambda_nm;
    if (l >= 380.0f && l < 440.0f)      { R = -(l - 440.0f) / 60.0f; B = 1.0f; }
    else if (l < 490.0f)                { G = (l - 440.0f) / 50.0f; B = 1.0f; }
    else if (l < 510.0f)                { G = 1.0f; B = -(l - 510.0f) / 20.0f; }
    else if (l < 580.0f)                { R = (l - 510.0f) / 70.0f; G = 1.0f; }
    else if (l < 645.0f)                { R = 1.0f; G = -(l - 645.0f) / 65.0f; }
    else if (l <= 780.0f)               { R = 1.0f; }
    *r = R; *g = G; *b = B;
}

static int hue_degrees(float lambda_nm, float* out) {
    float R, G, B;
    wavelength_rgb(lambda_nm, &R, &G, &B);
    float mx = fmaxf(R, fmaxf(G, B));
    float mn = fminf(R, fminf(G, B));
    if (mx == mn) return -1;
    float d = mx - mn, h;
    if (mx == R)      h = 60.0f * ((G - B) / d);
    else if (mx == G) h = 60.0f * ((B - R) / d + 2.0f);
    else              h = 60.0f * ((R - G) / d + 4.0f);
    if (h < 0.0f) h += 360.0f;
    *out = h;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const float apex = APEX_DEG * D2R;
    const float n550 = ice_index(550.0f);

    /* ---- 1. the 22-degree number is a minimum, not a choice ---- */
    float Dm = 0.0f, im = 0.0f;
    check("min_dev_ok", min_deviation(n550, apex, &Dm, &im) == 0);
    check("halo_is_about_22", fabsf(Dm / D2R - 22.0f) < 1.0f);
    check("imin_is_about_41", fabsf(im / D2R - 41.0f) < 1.0f);

    /* symmetric path: the minimum sits where incidence equals emergence */
    float r = asinf(sinf(im) / n550);
    check("symmetric_path", fabsf(r - apex / 2.0f) < 1e-4f);

    /* it really is a minimum: both neighbours deviate more */
    float dn = 0.0f, up = 0.0f, step = 2.0f * D2R;
    prism_deviation(im - step, n550, apex, &dn);
    prism_deviation(im + step, n550, apex, &up);
    check("dev_min_below", dn > Dm);
    check("dev_min_above", up > Dm);

    /* derivative dD/di vanishes at the minimum (finite difference) */
    float lo, hi, h = 0.01f * D2R;
    prism_deviation(im - h, n550, apex, &lo);
    prism_deviation(im + h, n550, apex, &hi);
    check("zero_slope_at_min", fabsf(hi - lo) / (2.0f * h) < 1e-3f);

    /* the 22 is NOT from the apex alone -- a 60-deg glass prism is ~38 deg */
    float dGl, iGl;
    min_deviation(1.5f, apex, &dGl, &iGl);
    check("not_just_apex", dGl / D2R > 35.0f && dGl / D2R < 40.0f);

    /* ---- 2. curvature and the tumbling width ---- */
    float k = 0.0f;
    check("curvature_ok", curvature_at_min(n550, apex, &k) == 0);
    /* finite-difference curvature; step must be well above the float
       cancellation floor of the second difference */
    float hc = 0.5f * D2R, c_lo, c_hi, c_mid;
    prism_deviation(im - hc, n550, apex, &c_lo);
    prism_deviation(im, n550, apex, &c_mid);
    prism_deviation(im + hc, n550, apex, &c_hi);
    check("curvature_matches_fd", fabsf(k - (c_hi - 2.0f * c_mid + c_lo) / (hc * hc)) < 1e-2f);

    const float sigma = 11.0f * D2R;
    float hw = tumble_halfwidth(k, sigma);
    float rin = Dm;
    float rout = Dm + hw;
    printf("rin_deg=%.4f\n", rin / D2R);
    printf("rout_deg=%.4f\n", rout / D2R);
    check("width_around_one_deg", hw / D2R > 0.8f && hw / D2R < 1.3f);
    check("width_scales_sigma2",
          fabsf(tumble_halfwidth(k, 2.0f * sigma) / hw - 4.0f) < 1e-3f);
    /* quadratic expansion holds over the tumble range to ~0.06 deg */
    float exact;
    prism_deviation(im + sigma, n550, apex, &exact);
    check("quadratic_ok", fabsf(exact - rout) < 0.1f * D2R);

    /* ---- 3. sharp inside, soft outside: the sqrt profile ---- */
    /* sample the radius CDF; the fraction of energy in the first tenth of
       the width is sqrt(0.1) = 0.316, vs 0.1 for a uniform (Gaussian-core) ring */
    float edge_zone = 0.0f;
    float rad = rin;
    int N = 10000;
    for (int s = 0; s < N; s++) {
        halo_sample_radius((s + 0.5f) / N, rin, rout, &rad);
        if (rad < rin + 0.1f * hw) edge_zone += 1.0f;
    }
    edge_zone /= N;
    check("sharp_inner_edge", fabsf(edge_zone - sqrtf(0.1f)) < 0.01f);
    check("inner_edge_not_uniform", edge_zone > 0.25f);

    /* every sample stays in [rin, rout]: no soft inner tail */
    float lo_r = rin, hi_r = rin;
    for (int s = 0; s <= N; s++) {
        halo_sample_radius((float)s / N, rin, rout, &rad);
        if (rad < lo_r) lo_r = rad;
        if (rad > hi_r) hi_r = rad;
    }
    check("no_inner_tail", lo_r >= rin - 1e-6f);
    check("fills_to_outer", fabsf(hi_r - rout) < 1e-4f);
    check("bad_u", halo_sample_radius(1.5f, rin, rout, &rad) == -1);

    /* ---- 4. colour: dispersion across the ring ---- */
    float d650, i650, d450, i450;
    min_deviation(ice_index(650.0f), apex, &d650, &i650);
    min_deviation(ice_index(450.0f), apex, &d450, &i450);
    /* blue has higher n and deviates MORE -> blue sits farther out */
    check("blue_outside_red", d450 > d650);
    check("red_is_inner", fabsf(d650 / D2R - 21.66f) < 0.05f);
    check("blue_is_outer", fabsf(d450 / D2R - 22.25f) < 0.05f);

    /* dispersion dD/dn = 1/cos(imin) on the minimum-deviation path */
    float nup = n550 + 1e-4f, dup, iup, ndn = n550 - 1e-4f, ddn, idn;
    min_deviation(nup, apex, &dup, &iup);
    min_deviation(ndn, apex, &ddn, &idn);
    float dDdn_fd = (dup - ddn) / (2.0f * 1e-4f);
    check("dDdn_matches_1_over_cos", fabsf(dDdn_fd - 1.0f / cosf(im)) < 1e-3f);
    (void)iup; (void)idn; (void)i650; (void)i450;

    /* dispersion as dD/dlambda = (dn/dlambda) / cos(imin) */
    float lam = 550.0f, dl = 5.0f;
    float dndl = (ice_index(lam + dl) - ice_index(lam - dl)) / (2.0f * dl);
    float dDdl = dndl / cosf(im);
    float dm1, dm2, _i;
    min_deviation(ice_index(lam - dl), apex, &dm1, &_i);
    min_deviation(ice_index(lam + dl), apex, &dm2, &_i);
    float dDdl_fd = (dm2 - dm1) / (2.0f * dl);
    check("dispersion_negative", dDdl < 0.0f);
    check("dispersion_matches_fd", fabsf(dDdl - dDdl_fd) < 1e-5f);
    printf("dispersion_deg_per_nm=%.5f\n", dDdl / D2R);

    /* hue at the inner and outer edge */
    float h_in = 0.0f, h_out = 0.0f;
    check("hue_inner_ok", hue_degrees(650.0f, &h_in) == 0);
    check("hue_outer_ok", hue_degrees(450.0f, &h_out) == 0);
    printf("hue_inner_deg=%.1f\n", h_in);
    printf("hue_outer_deg=%.1f\n", h_out);
    check("inner_is_red", h_in < 20.0f || h_in > 340.0f);
    check("outer_is_blue", h_out > 190.0f && h_out < 260.0f);
    check("hue_shifts_warm_to_cool", h_out > h_in + 120.0f);

    /* bad inputs */
    check("bad_index", min_deviation(0.9f, apex, &Dm, &im) == -1);
    float junk;
    check("tir_at_second_face", prism_deviation(0.05f, 1.31f, apex, &junk) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
