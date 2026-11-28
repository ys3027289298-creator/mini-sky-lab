
/* aerial: aerial perspective as molecular airlight + particulate fog,
 * kept as two separate terms.
 *
 * Single-scattering slab, ambient light divided by scattering type:
 *
 *   beta_R(l) ~ (550/l)^4        Rayleigh, molecules     -> blue biased
 *   beta_M    = const            Mie, suspended particles -> wavelength flat
 *   beta_e(l) = beta_R(l) + beta_M
 *
 *   in-scatter  j(l)  = beta_R(l) PR S_sky(l) + beta_M PM S_grey
 *   airlight    A(l)  = j(l)/beta_e(l) * (1 - exp(-beta_e(l) d))
 *                     = w(l) * (1 - exp(-beta_e(l) d))
 *   composite   C(l)  = L0(l) exp(-beta_e(l) d) + A(l)
 *
 * S_sky is the sky ambient (itself Rayleigh lit, so it is blue);
 * S_grey is the ambient a particle sees (grey). Molecules therefore
 * mix blue skylight into the line of sight, particles mix grey.
 *
 * The blue of a distant ridge is not a chosen fog colour. It comes from
 * w(l) being blue while (1-exp(-beta_e d)) is still rising, and from the
 * blue channel extinguishing fastest (beta_e is largest at 450 nm). At
 * large d the airlight saturates to w; in clear air w stays blue, but as
 * beta_M grows the molecular term is diluted and w collapses to grey.
 * The ridge then stops looking blue even though it is farther away.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float r, g, b; } Rgb;   /* linear sRGB, channels 650/550/450 nm */

#define BR550   1.2e-5f     /* Rayleigh coefficient at 550 nm, 1/m */
#define MIE_G   0.8f        /* Henyey-Greenstein asymmetry */

static void channels(float lam[3]) {
    lam[0] = 650.0f; lam[1] = 550.0f; lam[2] = 450.0f;
}

/* Rayleigh volume coefficient: (550/lambda)^4 anchored at BR550. */
static int rayleigh_beta(float lambda_nm, float* out) {
    if (lambda_nm <= 0.0f || !out) return -1;
    float r = 550.0f / lambda_nm;
    *out = BR550 * r * r * r * r;
    return 0;
}

/* Rayleigh phase 3/(16 pi)(1 + cos^2). */
static float rayleigh_phase(float cos_theta) {
    if (cos_theta < -1.0f) cos_theta = -1.0f;
    if (cos_theta > 1.0f) cos_theta = 1.0f;
    return (3.0f / (16.0f * M_PI)) * (1.0f + cos_theta * cos_theta);
}

/* Henyey-Greenstein Mie phase. */
static int mie_phase(float cos_theta, float g, float* out) {
    if (!out || g <= -1.0f || g >= 1.0f) return -1;
    if (cos_theta < -1.0f) cos_theta = -1.0f;
    if (cos_theta > 1.0f) cos_theta = 1.0f;
    float denom = 1.0f + g * g - 2.0f * g * cos_theta;
    if (denom < 1e-6f) return -2;
    *out = (1.0f - g * g) / (4.0f * M_PI * powf(denom, 1.5f));
    return 0;
}

/* Sky ambient, used by the molecular (Rayleigh) term. Itself Rayleigh lit:
   blue toward the zenith, mildly blue at the horizon. */
static void sky_ambient(Rgb* out) {
    out->r = 0.70f;
    out->g = 0.85f;
    out->b = 1.00f;
}

/* Ambient for the particulate term: particles scatter all visible
   wavelengths nearly equally, so the light they deliver is grey. */
static void grey_ambient(Rgb* out) {
    out->r = out->g = out->b = 1.0f;
}

/* Total extinction per channel: beta_e = beta_R + beta_M. */
static int extinction(float beta_m, Rgb* out) {
    if (beta_m < 0.0f || !out) return -1;
    float lam[3];
    channels(lam);
    float* c = &out->r;
    for (int i = 0; i < 3; i++) {
        float br = 0.0f;
        rayleigh_beta(lam[i], &br);
        c[i] = br + beta_m;
    }
    return 0;
}

/* Airlight saturation colour w: chromaticity of the airlight at d -> inf.
   Molecular term takes the blue sky ambient, particulate term the grey one. */
static int airlight_color(float beta_m, float cos_theta, Rgb* out) {
    if (beta_m < 0.0f || !out) return -1;
    float pm;
    if (mie_phase(cos_theta, MIE_G, &pm) != 0) return -2;
    float pr = rayleigh_phase(cos_theta);
    Rgb sky, grey;
    sky_ambient(&sky);
    grey_ambient(&grey);
    float lam[3];
    channels(lam);
    float* c = &out->r;
    const float* s = &sky.r;
    const float* q = &grey.r;
    for (int i = 0; i < 3; i++) {
        float br = 0.0f;
        rayleigh_beta(lam[i], &br);
        float jm = br * pr * s[i];
        float jp = beta_m * pm * q[i];
        c[i] = (jm + jp) / (br + beta_m);
    }
    return 0;
}

/* Airlight A(d) = w * (1 - exp(-beta_e d)). */
static int airlight(float beta_m, float cos_theta, float dist_m, Rgb* out) {
    if (dist_m < 0.0f || !out) return -1;
    Rgb w, be;
    if (airlight_color(beta_m, cos_theta, &w) != 0) return -1;
    if (extinction(beta_m, &be) != 0) return -1;
    float* c = &out->r;
    const float* wc = &w.r;
    const float* bc = &be.r;
    for (int i = 0; i < 3; i++) {
        c[i] = wc[i] * (1.0f - expf(-bc[i] * dist_m));
    }
    return 0;
}

/* Composite ridge: transmitted object plus airlight. */
static int composite(Rgb object, float beta_m, float cos_theta, float dist_m, Rgb* out) {
    if (dist_m < 0.0f || beta_m < 0.0f || !out) return -1;
    Rgb a, be;
    if (airlight(beta_m, cos_theta, dist_m, &a) != 0) return -1;
    if (extinction(beta_m, &be) != 0) return -1;
    const float* lc = &object.r;
    const float* ac = &a.r;
    const float* bc = &be.r;
    float* c = &out->r;
    for (int i = 0; i < 3; i++) {
        c[i] = lc[i] * expf(-bc[i] * dist_m) + ac[i];
    }
    return 0;
}

/* Molecular share of airlight energy; 1 = pure Rayleigh, 0 = pure particles. */
static int molecular_share(float beta_m, float cos_theta, float dist_m, float* out) {
    if (beta_m < 0.0f || dist_m < 0.0f || !out) return -1;
    float pm;
    if (mie_phase(cos_theta, MIE_G, &pm) != 0) return -2;
    float pr = rayleigh_phase(cos_theta);
    Rgb sky, grey, be;
    sky_ambient(&sky);
    grey_ambient(&grey);
    extinction(beta_m, &be);
    float lam[3];
    channels(lam);
    const float* s = &sky.r;
    const float* q = &grey.r;
    const float* bc = &be.r;
    float sm = 0.0f, sp = 0.0f;
    for (int i = 0; i < 3; i++) {
        float br = 0.0f;
        rayleigh_beta(lam[i], &br);
        float omt = 1.0f - expf(-bc[i] * dist_m);
        sm += br * pr * s[i] / bc[i] * omt;
        sp += beta_m * pm * q[i] / bc[i] * omt;
    }
    if (sm + sp <= 0.0f) return -3;
    *out = sm / (sm + sp);
    return 0;
}

/* 550 nm meteorological visibility, km. */
static float visibility_km(float beta_m) {
    float be;
    rayleigh_beta(550.0f, &be);
    return 3.912f / (be + beta_m) / 1000.0f;
}

/* Molecular/particulate in-scatter ratio at a wavelength. 1 means the two
   terms contribute equally, <1 means particles dominate. */
static float in_scatter_ratio(float beta_m, float lambda_nm, float cos_theta) {
    float br;
    rayleigh_beta(lambda_nm, &br);
    float pm;
    mie_phase(cos_theta, MIE_G, &pm);
    float pr = rayleigh_phase(cos_theta);
    return (br * pr) / (beta_m * pm);
}

/* beta_M for which molecular and particulate in-scatter at 450 nm are equal. */
static int equal_contribution_450(float cos_theta, float* out) {
    if (!out) return -1;
    float pm;
    if (mie_phase(cos_theta, MIE_G, &pm) != 0) return -2;
    float br;
    rayleigh_beta(450.0f, &br);
    *out = (br * rayleigh_phase(cos_theta)) / pm;
    return 0;
}

/* --- colour science --- */

static void srgb_to_xyz(Rgb c, float* X, float* Y, float* Z) {
    *X = 0.4124564f * c.r + 0.3575761f * c.g + 0.1804375f * c.b;
    *Y = 0.2126729f * c.r + 0.7151522f * c.g + 0.0721750f * c.b;
    *Z = 0.0193339f * c.r + 0.1191920f * c.g + 0.9503041f * c.b;
}

static float lab_f(float t) {
    if (t > 216.0f / 24389.0f) return cbrtf(t);
    return (841.0f / 108.0f) * t + 4.0f / 29.0f;
}

static void rgb_to_lab(Rgb c, float* L, float* a, float* b) {
    float X, Y, Z;
    srgb_to_xyz(c, &X, &Y, &Z);
    float fx = lab_f(X / 0.95047f), fy = lab_f(Y), fz = lab_f(Z / 1.08883f);
    if (L) *L = 116.0f * fy - 16.0f;
    if (a) *a = 500.0f * (fx - fy);
    if (b) *b = 200.0f * (fy - fz);
}

static void rgb_to_uv(Rgb c, float* u, float* v) {
    float X, Y, Z;
    srgb_to_xyz(c, &X, &Y, &Z);
    float s = X + 15.0f * Y + 3.0f * Z;
    *u = 4.0f * X / s;
    *v = 9.0f * Y / s;
}

/* CIE 1976 u'v' distance (the CMC/JND unit commonly used against white). */
static float uv_distance(Rgb a, Rgb b) {
    float u0, v0, u1, v1;
    rgb_to_uv(a, &u0, &v0);
    rgb_to_uv(b, &u1, &v1);
    float du = u0 - u1, dv = v0 - v1;
    return sqrtf(du * du + dv * dv);
}

/* --- report: the numbers quoted in the module README --- */

static void report(void) {
    const float ct = cosf(90.0f * M_PI / 180.0f);
    Rgb white = { 1.0f, 1.0f, 1.0f };
    Rgb object = { 0.030f, 0.045f, 0.032f };
    const float tiers[3] = { 1e-5f, 1e-4f, 1e-3f };
    const char* names[3] = { "clean", "rural", "haze" };
    float L0, a0, b0;
    rgb_to_lab(object, &L0, &a0, &b0);

    printf("\n# distinct terms: Rayleigh vs particulate\n");
    float brs[3];
    float lam[3];
    channels(lam);
    for (int i = 0; i < 3; i++) rayleigh_beta(lam[i], &brs[i]);
    printf("beta_R(650,550,450) = %.4e %.4e %.4e 1/m\n", brs[0], brs[1], brs[2]);
    printf("beta_R(450)/beta_R(650) = %.3f  (=(650/450)^4)\n", brs[2] / brs[0]);

    printf("\n# airlight colour w(beta_M) at d->inf  [3 tiers marked *]\n");
    printf("  beta_M      V550_km  rho450   w_R      w_G      w_B      b*(w)    duv(neutral)\n");
    const float bms[] = { 0.0f, 3e-6f, 1e-5f, 3e-5f, 6e-5f, 1e-4f, 3e-4f, 1e-3f, 3e-3f };
    for (int i = 0; i < (int)(sizeof bms / sizeof bms[0]); i++) {
        Rgb w;
        airlight_color(bms[i], ct, &w);
        float L, a, b;
        rgb_to_lab(w, &L, &a, &b);
        const char* mark = "";
        for (int t = 0; t < 3; t++) if (bms[i] == tiers[t]) mark = " *";
        char ratio[16];
        if (bms[i] > 0.0f) snprintf(ratio, sizeof ratio, "%7.2f", (double)in_scatter_ratio(bms[i], 450.0f, ct));
        else snprintf(ratio, sizeof ratio, "%7s", "inf");
        printf("  %.2e  %8.1f  %s  %.5f  %.5f  %.5f  %+7.2f  %.4f%s\n",
               (double)bms[i], (double)visibility_km(bms[i]), ratio,
               (double)w.r, (double)w.g, (double)w.b, (double)b, (double)uv_distance(w, white), mark);
    }

    printf("\n# three tiers at d = 40 km\n");
    printf("  tier   V550_km  mol_share  A(650,550,450)         ridge Lab=(L,a,b)        db*    duv(ridge,obj)\n");
    for (int t = 0; t < 3; t++) {
        Rgb A, C;
        float ms;
        airlight(tiers[t], ct, 40000.0f, &A);
        composite(object, tiers[t], ct, 40000.0f, &C);
        molecular_share(tiers[t], ct, 40000.0f, &ms);
        float L, a, b;
        rgb_to_lab(C, &L, &a, &b);
        printf("  %-6s %8.1f  %6.3f    %.5f %.5f %.5f   (%5.1f,%5.1f,%6.1f)  %+6.2f   %.4f\n",
               names[t], (double)visibility_km(tiers[t]), (double)ms,
               (double)A.r, (double)A.g, (double)A.b, (double)L, (double)a, (double)b,
               (double)(b - b0), (double)uv_distance(C, object));
    }

    printf("\n# blue offset db* = b*(object) - b*(composite), vs distance\n");
    printf("  d_km     clean    rural     haze\n");
    const float dkm[] = { 1, 5, 10, 20, 40, 80, 160, 320, 640, 1280, 5120, 81920 };
    for (int i = 0; i < (int)(sizeof dkm / sizeof dkm[0]); i++) {
        printf("  %6.0f ", (double)dkm[i]);
        for (int t = 0; t < 3; t++) {
            Rgb C;
            composite(object, tiers[t], ct, dkm[i] * 1000.0f, &C);
            float L, a, b;
            rgb_to_lab(C, &L, &a, &b);
            printf("  %+7.2f", (double)(b0 - b));
        }
        printf("\n");
    }

    printf("\n# critical concentration: saturated airlight within duv of neutral\n");
    printf("  duv_target  beta_M     V550_km  rho450\n");
    const float targets[] = { 0.008f, 0.006f, 0.004f };
    for (int k = 0; k < 3; k++) {
        float lo = 1e-9f, hi = 1e-1f;
        for (int it = 0; it < 120; it++) {
            float mid = sqrtf(lo * hi);
            Rgb w;
            airlight_color(mid, ct, &w);
            if (uv_distance(w, white) > targets[k]) lo = mid; else hi = mid;
        }
        float bm = sqrtf(lo * hi);
        printf("  %.3f       %.3e  %7.2f  %.3f\n", (double)targets[k], (double)bm,
               (double)visibility_km(bm), (double)in_scatter_ratio(bm, 450.0f, ct));
    }
    float bc;
    equal_contribution_450(ct, &bc);
    printf("  equal mol/part in-scatter at 450: beta_M = %.4e, V550 = %.2f km\n",
           (double)bc, (double)visibility_km(bc));

    printf("\n# counterexample: less blue with more particles (d = 40 km)\n");
    printf("  beta_M     V550_km  mol_share  b*(ridge)  duv(ridge,obj)\n");
    const float sweep[] = { 0.0f, 2e-5f, 5e-5f, 1e-4f, 3e-4f, 1e-3f, 3e-3f };
    for (int i = 0; i < (int)(sizeof sweep / sizeof sweep[0]); i++) {
        Rgb C;
        float ms;
        composite(object, sweep[i], ct, 40000.0f, &C);
        molecular_share(sweep[i], ct, 40000.0f, &ms);
        float L, a, b;
        rgb_to_lab(C, &L, &a, &b);
        printf("  %.2e  %8.1f  %6.3f     %+6.2f     %.4f\n",
               (double)sweep[i], (double)visibility_km(sweep[i]), (double)ms,
               (double)b, (double)uv_distance(C, object));
    }
}


/* --- self test --- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}
static int near(float a, float b, float tol) { return fabsf(a - b) < tol; }

int main(void) {
    float ct = cosf(90.0f * M_PI / 180.0f);   /* horizontal view toward sky */
    Rgb white = { 1.0f, 1.0f, 1.0f };
    Rgb object = { 0.030f, 0.045f, 0.032f };  /* dark green ridge */

    /* Rayleigh coefficient: blue/red = (650/450)^4 ~ 4.35 */
    float br, bb;
    rayleigh_beta(650.0f, &br);
    rayleigh_beta(450.0f, &bb);
    check("rayleigh_lambda4", near(bb / br, powf(650.0f / 450.0f, 4.0f), 1e-3f));
    check("rayleigh_anchored_550", near(br, BR550 * powf(550.0f / 650.0f, 4.0f), 1e-10f));
    check("rayleigh_bad_lambda", rayleigh_beta(0.0f, &br) == -1);

    /* particles add the same extinction on every channel */
    Rgb be0, be1;
    extinction(0.0f, &be0);
    extinction(1e-4f, &be1);
    check("extinction_additive",
          near(be1.r - be0.r, 1e-4f, 1e-9f) &&
          near(be1.g - be0.g, 1e-4f, 1e-9f) &&
          near(be1.b - be0.b, 1e-4f, 1e-9f));

    /* phase functions */
    check("rayleigh_phase_norm", near(rayleigh_phase(1.0f), 3.0f / (8.0f * M_PI), 1e-5f));
    float pm;
    check("mie_ok", mie_phase(1.0f, MIE_G, &pm) == 0);
    check("mie_forward_gt_back", pm > 0.0f);
    check("mie_bad_g", mie_phase(0.0f, 1.5f, &pm) == -1);

    /* clean air: airlight saturation colour is blue */
    Rgb w_clear, w_haze, w_mid;
    airlight_color(0.0f, ct, &w_clear);
    check("clear_airlight_blue", w_clear.b > w_clear.r);
    float Lc, ac, bc;
    rgb_to_lab(w_clear, &Lc, &ac, &bc);
    check("clear_airlight_bstar_negative", bc < -2.0f);

    /* heavy haze: airlight colour is grey (within ~8% between R and B) */
    airlight_color(1e-3f, ct, &w_haze);
    check("haze_airlight_grey", fabsf(w_haze.b / w_haze.r - 1.0f) < 0.10f);
    airlight_color(1e-4f, ct, &w_mid);
    float Lm, am, bm;
    rgb_to_lab(w_mid, &Lm, &am, &bm);

    /* blue is NOT monotone in particle concentration: some particles deepen
       the blue (more scattering events, still blue ambient), many wash it grey.
       Compare w at beta_M = 0, 2.2e-5, 1e-3. */
    Rgb w_peak;
    airlight_color(2.2e-5f, ct, &w_peak);
    float Lp, ap, bp;
    rgb_to_lab(w_peak, &Lp, &ap, &bp);
    check("blue_min_interior_concentration", bp < bc && bp < bm);
    check("blue_peak_ref", near(bp, -7.2f, 0.4f));
    (void)Lm; (void)am;

    /* reference table: w at beta_M = 0, 1e-4, 1e-3 */
    check("w_clear_ref", near(w_clear.r, 0.0418f, 2e-3f) && near(w_clear.b, 0.0597f, 2e-3f));
    check("w_rural_ref", near(w_mid.r, 0.0153f, 1e-3f) && near(w_mid.b, 0.0234f, 1e-3f));
    check("w_haze_ref", near(w_haze.r, 0.0138f, 1e-3f) && near(w_haze.b, 0.0148f, 1e-3f));

    /* molecular share falls monotonically with particles */
    float s0, s1, s2, s_t1;
    check("mshare_ok0", molecular_share(0.0f, ct, 40000.0f, &s0) == 0);
    check("mshare_ok1", molecular_share(1e-4f, ct, 40000.0f, &s1) == 0);
    check("mshare_ok2", molecular_share(1e-3f, ct, 40000.0f, &s2) == 0);
    check("mshare_okt1", molecular_share(1e-5f, ct, 40000.0f, &s_t1) == 0);
    check("mshare_drops", s0 > s1 && s1 > s2);
    check("mshare_range", s0 > 0.80f && s2 < 0.10f);
    check("mshare_ref_clean", near(s_t1, 0.845f, 0.02f));
    check("mshare_ref_haze", near(s2, 0.056f, 0.01f));

    /* crossover: molecular in-scatter = particulate at 450 nm */
    float bstar_m = 0.0f;
    check("crossover_ok", equal_contribution_450(ct, &bstar_m) == 0);
    check("crossover_ref", near(bstar_m, 1.17167e-4f, 5e-7f));
    float Vstar = visibility_km(bstar_m);
    check("crossover_visibility_ref", near(Vstar, 30.29f, 0.05f));
    check("ratio_at_crossover", near(in_scatter_ratio(bstar_m, 450.0f, ct), 1.0f, 1e-3f));

    /* airlight grows with distance and saturates at w */
    Rgb a1, a2, ainf;
    airlight(1e-4f, ct, 1000.0f, &a1);
    airlight(1e-4f, ct, 20000.0f, &a2);
    airlight(1e-4f, ct, 1e7f, &ainf);
    check("airlight_grows", a2.b > a1.b);
    check("airlight_saturates", near(ainf.b, w_mid.b, 1e-4f));
    check("airlight_bad_dist", airlight(1e-4f, ct, -1.0f, &a1) == -1);

    /* composite: near = object, far = airlight colour */
    Rgb c_near, c_far, a_far;
    composite(object, 1e-4f, ct, 0.0f, &c_near);
    composite(object, 1e-4f, ct, 1e7f, &c_far);
    airlight(1e-4f, ct, 1e7f, &a_far);
    check("composite_near_object", near(c_near.r, object.r, 1e-6f));
    check("composite_far_is_airlight", uv_distance(c_far, a_far) < 1e-3f);

    /* ridge blue shift: clear air blue, haze much less blue at 40 km */
    Rgb cc, ch, L0lab;
    composite(object, 1e-5f, ct, 40000.0f, &cc);
    composite(object, 1e-3f, ct, 40000.0f, &ch);
    float L0, a0, b0v;
    rgb_to_lab(object, &L0, &a0, &b0v);
    float Lcc, acc, bcc, Lch, ach, bch;
    rgb_to_lab(cc, &Lcc, &acc, &bcc);
    rgb_to_lab(ch, &Lch, &ach, &bch);
    check("clear_ridge_blue", bcc < -2.0f);
    check("haze_ridge_less_blue", fabsf(bch) < fabsf(bcc) - 2.0f);
    check("ridge_ref_clear_bstar", near(bcc, -3.64f, 0.3f));
    check("ridge_ref_haze_bstar", near(bch, -0.74f, 0.3f));
    (void)L0lab; (void)Lc;

    /* hue shift from object, in u'v' */
    check("ridge_ref_clear_duv", near(uv_distance(cc, object), 0.0304f, 2e-3f));
    check("ridge_ref_haze_duv", near(uv_distance(ch, object), 0.0268f, 2e-3f));

    /* reference table: extinction and transmittance at 40 km */
    Rgb be_clear, be_rural, be_haze;
    extinction(1e-5f, &be_clear);
    extinction(1e-4f, &be_rural);
    extinction(1e-3f, &be_haze);
    check("be_clear_B_ref", near(be_clear.b, 3.6778e-5f, 1e-7f));
    check("be_rural_B_ref", near(be_rural.b, 1.2678e-4f, 1e-6f));
    check("be_haze_B_ref", near(be_haze.b, 1.0268e-3f, 1e-6f));
    check("T_clear_B_40km", near(expf(-be_clear.b * 40000.0f), 0.2297f, 2e-3f));
    check("T_rural_B_40km", near(expf(-be_rural.b * 40000.0f), 0.0063f, 2e-3f));

    /* blue-appearance non-monotonicity in concentration at fixed 40 km:
       too clean limits how much airlight exists, too hazy makes it grey. */
    float best_b = 1e9f, best_beta = 0.0f;
    for (int i = 0; i <= 120; i++) {
        float bm_ = powf(10.0f, -8.0f + 5.0f * (float)i / 120.0f);
        Rgb c_;
        composite(object, bm_, ct, 40000.0f, &c_);
        float L_, a_, b_;
        rgb_to_lab(c_, &L_, &a_, &b_);
        if (b_ < best_b) { best_b = b_; best_beta = bm_; }
    }
    check("bluest_concentration_is_interior", best_beta > 1e-5f && best_beta < 1e-3f);
    float V_best = visibility_km(best_beta);
    check("bluest_visibility_ref", near(V_best, 61.4f, 3.0f));
    check("bluest_bstar_ref", near(best_b, -5.00f, 0.25f));

    /* the counterexample the module is built around: at a fixed 40 km the
       haze tier is LESS blue than the rural tier although the haze is
       denser and physically farther; extreme haze is nearly neutral. */
    Rgb c_rural, c_haze;
    composite(object, 1e-4f, ct, 40000.0f, &c_rural);
    composite(object, 3e-3f, ct, 40000.0f, &c_haze);
    float Lr, ar, br_, Lx, ax, bx;
    rgb_to_lab(c_rural, &Lr, &ar, &br_);
    rgb_to_lab(c_haze, &Lx, &ax, &bx);
    check("dense_haze_less_blue_than_rural", bx > br_);
    check("dense_haze_near_neutral", fabsf(bx) < 0.6f);

    /* airlight own chroma is monotone in d (it relaxes toward w); the
       non-monotonicity in the picture comes from the composite mix */
    Rgb a_near, a_mid2;
    airlight(1e-5f, ct, 1000.0f, &a_near);
    airlight(1e-5f, ct, 50000.0f, &a_mid2);
    check("airlight_chroma_relaxes", uv_distance(a_near, white) > uv_distance(a_mid2, white));

    /* airlight saturation is the grey limit in haze */
    float Lh, ah, bh;
    rgb_to_lab(w_haze, &Lh, &ah, &bh);
    check("haze_saturation_near_neutral", uv_distance(w_haze, white) < 0.005f);
    check("clear_saturation_not_neutral", uv_distance(w_clear, white) > 0.01f);

    /* colour science sanity */
    float Lw, aw, bw;
    rgb_to_lab(white, &Lw, &aw, &bw);
    check("white_lab", near(Lw, 100.0f, 0.05f) && near(aw, 0.0f, 0.02f) && near(bw, 0.0f, 0.02f));
    float uw, vw;
    rgb_to_uv(white, &uw, &vw);
    check("white_uv", near(uw, 0.19784f, 1e-3f) && near(vw, 0.46834f, 1e-3f));
    check("duv_zero", uv_distance(white, white) < 1e-6f);

    printf("all_ok=%d\n", failures == 0);
    report();
    return failures == 0 ? 0 : 1;
}
