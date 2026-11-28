
/* rainbow: deviation extrema, Alexander's dark band interval and darkness.
 *
 * Geometric optics for a spherical water droplet, n = 4/3.
 *
 * Deviation of a ray entering with incidence angle i, refracted to r:
 *   p = 1 (primary bow,   1 internal reflection): D = pi + 2i - 4r
 *   p = 2 (secondary bow, 2 internal reflections): D = 2pi + 2i - 6r
 * General branch: D_p = p*pi + 2i - 2(p+1)r, sin r = sin i / n.
 *
 * dD/di = 0 gives the stationary incidence i* = acos(sqrt((n^2-1)/(p(p+2)))),
 * a minimum of D for odd p and a maximum for even p.
 *
 * Backscatter (antisolar) radius of a bow:
 *   primary   theta1 = pi - D1_min
 *   secondary theta2 = D2_max - pi
 * Alexander's dark band is theta in [theta1, theta2]: no internal-reflection
 * branch can scatter into it, only direct external reflection contributes.
 * Its angular width is the difference of the two deviations flanking the
 * backscatter direction D = pi:
 *   width = (D2_max - pi) - (pi - D1_min) = D2_max + D1_min - 2*pi.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define N_WATER 1.33333333333333f
#define N_THETA 7201               /* 0.025 deg bins over [0, pi] */
#define N_RAY   400001

static float deg(float rad) { return rad * 180.0f / M_PI; }

/* stationary incidence angle of branch p (p >= 1) */
static int rainbow_extremum(int p, float* i_out, float* r_out, float* D_out) {
    if (p < 1) return -1;
    float c2 = (N_WATER * N_WATER - 1.0f) / (float)(p * (p + 2));
    if (c2 <= 0.0f || c2 >= 1.0f) return -2;
    float i = acosf(sqrtf(c2));
    float r = asinf(sinf(i) / N_WATER);
    float D = (float)p * M_PI + 2.0f * i - 2.0f * (float)(p + 1) * r;
    if (i_out) *i_out = i;
    if (r_out) *r_out = r;
    if (D_out) *D_out = D;
    return 0;
}

/* Alexander dark band: antisolar radii of the two edges and the width */
static int alexander_band(float* theta1, float* theta2, float* width) {
    float i1, r1, D1, i2, r2, D2;
    if (rainbow_extremum(1, &i1, &r1, &D1) != 0) return -1;
    if (rainbow_extremum(2, &i2, &r2, &D2) != 0) return -1;
    float t1 = M_PI - D1;            /* primary bow radius   */
    float t2 = D2 - M_PI;            /* secondary bow radius */
    if (theta1) *theta1 = t1;
    if (theta2) *theta2 = t2;
    if (width) *width = t2 - t1;     /* == D2 + D1 - 2*pi    */
    return 0;
}

/* Fresnel reflectance of one interface, unpolarized average */
static float fresnel_R(float i, float r) {
    if (i <= 1e-6f) {                /* normal incidence: ((n-1)/(n+1))^2 */
        float q = (N_WATER - 1.0f) / (N_WATER + 1.0f);
        return q * q;
    }
    float rs = sinf(i - r) / sinf(i + r);
    float rp = tanf(i - r) / tanf(i + r);
    return 0.5f * (rs * rs + rp * rp);
}

/* External-reflection background radiance at backscatter angle theta.
 * The branch maps i = theta/2 with |d theta/di| = 2, and
 * dP/dOmega = R sin i cos i / (sin theta * 2) = R/4. */
static float external_reflection(float theta) {
    float i = 0.5f * theta;
    float r = asinf(sinf(i) / N_WATER);
    return fresnel_R(i, r) / 4.0f;
}

/* Geometric-optics radiance per backscatter-angle bin.
 * Energy histogram: deposit the incident annulus power of every sampled ray
 * into the bin of its backscatter angle, then divide each bin's energy by its
 * annulus solid angle dOmega = 2 pi sin(theta) dtheta. Caustics stay finite.
 * branch selects 0 = external reflection, 1 = p=1, 2 = p=2 (or -1 = total). */
static void build_intensity(int branch, float out[N_THETA]) {
    float energy[N_THETA] = {0};
    float di = (M_PI / 2.0f) / (float)(N_RAY - 1);
    float dth = M_PI / (float)(N_THETA - 1);

    for (int k = 1; k < N_RAY; k++) {
        float i = (M_PI / 2.0f) * (float)k / (float)(N_RAY - 1);
        float r = asinf(sinf(i) / N_WATER);
        float R = fresnel_R(i, r);
        float T = 1.0f - R;
        float measure = 2.0f * M_PI * sinf(i) * cosf(i) * di;

        if (branch == 0 || branch < 0) {
            float theta = 2.0f * i;                     /* ext: D = pi - 2i */
            int j = (int)(theta / dth + 0.5f);
            if (j < N_THETA) energy[j] += R * measure;
        }
        for (int p = 1; p <= 2; p++) {
            if (branch >= 0 && branch != p) continue;   /* skip unless asked */
            float D = (float)p * M_PI + 2.0f * i -
                      2.0f * (float)(p + 1) * r;
            float w = T * T * powf(R, (float)p);
            float theta = fabsf(M_PI - D);
            int j = (int)(theta / dth + 0.5f);
            if (j > 0 && j < N_THETA) energy[j] += w * measure;
        }
    }
    for (int j = 1; j < N_THETA - 1; j++) {
        float d_omega = 2.0f * M_PI * sinf((float)j * dth) * dth;
        out[j] = energy[j] / d_omega;
    }
    out[0] = out[N_THETA - 1] = 0.0f;
}

/* area-weighted mean of a radiance array over [lo, hi] in radians */
static float window_mean(const float arr[N_THETA], float lo, float hi) {
    float dth = M_PI / (float)(N_THETA - 1);
    int a = (int)(lo / dth), b = (int)(hi / dth);
    float num = 0.0f, den = 0.0f;
    for (int j = a; j <= b && j < N_THETA; j++) {
        float wgt = sinf((float)j * dth);
        num += arr[j] * wgt;
        den += wgt;
    }
    return den > 0.0f ? num / den : 0.0f;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* stationary angles: textbook values for n = 4/3 */
    float i1, r1, D1;
    check("p1_ok", rainbow_extremum(1, &i1, &r1, &D1) == 0);
    check("p1_incidence_59_4", fabsf(deg(i1) - 59.39f) < 0.05f);
    check("p1_refraction_40_2", fabsf(deg(r1) - 40.20f) < 0.05f);
    check("p1_deviation_138", fabsf(deg(D1) - 137.97f) < 0.1f);

    float i2, r2, D2;
    check("p2_ok", rainbow_extremum(2, &i2, &r2, &D2) == 0);
    check("p2_incidence_71_8", fabsf(deg(i2) - 71.83f) < 0.05f);
    check("p2_deviation_231", fabsf(deg(D2) - 230.98f) < 0.1f);
    check("bad_branch", rainbow_extremum(0, 0, 0, 0) == -1);

    /* bow radii and the dark band */
    float t1 = 0.0f, t2 = 0.0f, width = 0.0f;
    check("band_ok", alexander_band(&t1, &t2, &width) == 0);
    check("primary_radius_42", fabsf(deg(t1) - 42.03f) < 0.1f);
    check("secondary_radius_51", fabsf(deg(t2) - 50.98f) < 0.1f);
    check("band_width_8_95", fabsf(deg(width) - 8.95f) < 0.1f);
    /* width must equal the deviation-difference expression */
    float width_from_dev = D2 + D1 - 2.0f * M_PI;
    check("width_matches_deviation_diff", fabsf(width - width_from_dev) < 1e-5f);

    /* Fresnel normal incidence: R(0) = ((n-1)/(n+1))^2 ~= 0.0204 */
    float R0 = fresnel_R(0.0f, 0.0f);
    float q = (N_WATER - 1.0f) / (N_WATER + 1.0f);
    check("fresnel_normal", fabsf(R0 - q * q) < 1e-6f);
    /* reflectance is small at normal incidence and approaches 1 near grazing
     * (it is not monotone point-to-point: the p-polarized component dips at
     * the Brewster angle) */
    float R_near_normal = fresnel_R(5.0f * M_PI / 180.0f,
                                    asinf(sinf(5.0f * M_PI / 180.0f) / N_WATER));
    float R_near_grazing = fresnel_R(85.0f * M_PI / 180.0f,
                                     asinf(sinf(85.0f * M_PI / 180.0f) / N_WATER));
    check("fresnel_rises_to_grazing",
          R_near_normal < 0.03f && R_near_grazing > 0.5f);

    /* analytic external-reflection background: I_ext = R(theta/2)/4.
     * Compare on the well-resolved mid-range; near theta=0 the finite 0.025
     * deg bins dominate the discretization error. */
    float ext_hist[N_THETA];
    build_intensity(0, ext_hist);
    float dth = M_PI / (float)(N_THETA - 1);
    float max_rel = 0.0f;
    for (int deg_i = 10; deg_i <= 170; deg_i += 5) {
        float theta = (float)deg_i * M_PI / 180.0f;
        int j = (int)(theta / dth + 0.5f);
        float analytic = external_reflection(theta);
        float rel = fabsf(ext_hist[j] - analytic) / analytic;
        if (rel > max_rel) max_rel = rel;
    }
    printf("ext_analytic_max_rel_err=%.4f\n", max_rel);
    check("ext_matches_analytic", max_rel < 0.02f);

    /* branch support: p=1 only inside theta1, p=2 only outside theta2 */
    float p1[N_THETA], p2[N_THETA], total[N_THETA];
    build_intensity(1, p1);
    build_intensity(2, p2);
    build_intensity(-1, total);
    int jm = (int)(0.5f * (t1 + t2) / dth);
    check("p1_zero_in_band", p1[jm] == 0.0f);
    check("p2_zero_in_band", p2[jm] == 0.0f);
    check("band_only_external",
          fabsf(total[jm] - ext_hist[jm]) <= 1e-7f * (total[jm] + 1.0f));
    check("p1_supports_inside", p1[(int)(0.3f / dth)] > 0.0f);
    check("p2_supports_outside", p2[(int)((t2 + 0.1f) / dth)] > 0.0f);

    /* darkness: band background vs rain-column light in equal-width windows
     * flanking it, each guarded 0.5 deg away from the GO caustic. */
    float guard = 0.5f * M_PI / 180.0f;
    float bandmean = window_mean(ext_hist, t1 + guard, t2 - guard);
    float inside = window_mean(total, t1 - width + guard, t1 - guard);
    float outside = window_mean(total, t2 + guard, t2 + width - guard);
    float q_mean = bandmean / (0.5f * (inside + outside));
    float q_in = bandmean / inside;
    float q_out = bandmean / outside;
    printf("band_radiance=%.5f inside=%.5f outside=%.5f\n",
           bandmean, inside, outside);
    printf("dark_multiplier: inside=%.4f outside=%.4f mean=%.4f\n",
           q_in, q_out, q_mean);
    printf("dark_percent:    inside=%.1f outside=%.1f mean=%.1f\n",
           100.0f * (1.0f - q_in), 100.0f * (1.0f - q_out),
           100.0f * (1.0f - q_mean));
    /* well clear of noise: mean multiplier ~0.065, i.e. ~93% darker */
    check("darkness_visible", q_mean > 0.04f && q_mean < 0.12f);
    check("darkness_value", fabsf(q_mean - 0.065f) < 0.10f * 0.065f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
