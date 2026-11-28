
/* silver: cloud-edge silver lining (sun just behind the limb).
 *
 * Peak intensity = term1 + term2:
 *   term1  grazing unscattered sunlight diffracted at the curved edge,
 *          Fresnel-integral profile I(v) = 1/2 [(C(v)+1/2)^2 + (S(v)+1/2)^2]
 *   term2  forward lobe of the droplet Mie phase function near 0 deg,
 *          single-scattered along the grazing chord of the edge
 *
 * Width: a ray passing at standoff x above a curved edge of radius R
 * accumulates path difference x^2/(2R) against the grazing ray (sagitta).
 * Fringes stay coherent while this is below the coherence length L_c,
 * so w = sqrt(L_c R). Monochromatic limit L_c = lambda -> w = sqrt(lambda R);
 * white light uses L_c = lambda^2/dlambda.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* scene constants (standard/measured values, not tuned) */
#define LAMBDA     5.5e-7   /* m, 550 nm photopic peak */
#define DLAMBDA    3.0e-7   /* m, effective visible bandwidth ~300 nm */
#define SUN_DIAM   0.0093   /* rad, solar angular diameter */
#define SUN_OMEGA  (M_PI * SUN_DIAM * SUN_DIAM / 4.0)
#define WATER_N    1.333
#define DROPLET_R  1.0e-5   /* m, 10 um cloud droplet */
#define BETA_CLOUD 0.03     /* 1/m, cumulus extinction (~30/km) */
#define EDGE_H     0.5      /* m, exponential density falloff at the edge */
#define EDGE_R     5.0      /* m, curvature radius of a typical billow */
#define OBS_D      1500.0   /* m, observer-cloud distance */
#define RAD_PER_PX (M_PI / 180.0 * 60.0 / 1080.0) /* 1080 px over 60 deg vfov */

/* ---------- term 1: Fresnel edge diffraction ---------- */

static void fresnel_cs(double v, double* c, double* s) {
    if (v < 0.0) { fresnel_cs(-v, c, s); *c = -*c; *s = -*s; return; }
    if (v > 8.0) { /* asymptotic */
        double a = M_PI * v * v / 2.0;
        *c = 0.5 + sin(a) / (M_PI * v);
        *s = 0.5 - cos(a) / (M_PI * v);
        return;
    }
    int n = 4096, i;
    double h = v / n, sc = 0.0, ss = 0.0;
    for (i = 0; i <= n; i++) {
        double t = i * h, ph = M_PI * t * t / 2.0;
        double w = (i == 0 || i == n) ? 1.0 : (i & 1) ? 4.0 : 2.0;
        sc += w * cos(ph);
        ss += w * sin(ph);
    }
    *c = sc * h / 3.0;
    *s = ss * h / 3.0;
}

static double diffr_intensity(double v) {
    double c, s;
    fresnel_cs(v, &c, &s);
    double a = c + 0.5, b = s + 0.5;
    return 0.5 * (a * a + b * b);
}

/* diffraction profile on a grid, for convolution */
#define NV 2048
#define V0 (-6.0)
#define V1 (10.0)
static double diffr_grid[NV];

static void build_grid(void) {
    int i;
    for (i = 0; i < NV; i++)
        diffr_grid[i] = diffr_intensity(V0 + (V1 - V0) * i / (NV - 1));
}

static double diffr_at(double v) {
    if (v <= V0) return diffr_grid[0];
    if (v >= V1) return 1.0;
    double u = (v - V0) / (V1 - V0) * (NV - 1);
    int i = (int)u;
    double f = u - i;
    return diffr_grid[i] * (1.0 - f) + diffr_grid[i + 1] * f;
}

/* convolve the fringe pattern with the uniform solar disk;
 * W = disk radius in fringe (v) units */
static double smeared_intensity(double v, double W) {
    int N = 512, k;
    double acc = 0.0, wsum = 0.0;
    for (k = 0; k < N; k++) {
        double u = -1.0 + 2.0 * (k + 0.5) / N;   /* disk marginal coordinate */
        double w = sqrt(1.0 - u * u);            /* uniform-disk marginal weight */
        acc += w * diffr_at(v - W * u);
        wsum += w;
    }
    return acc / wsum;
}

/* ---------- silver-lining width ---------- */

/* w = sqrt(L_c R): coherence length times edge curvature radius */
static double silver_width(double lambda, double R) {
    return sqrt(lambda * R);
}

/* ---------- term 2: Mie forward lobe (Bohren-Huffman) ---------- */

typedef struct { double re, im; } Cx;
static Cx cx(double re, double im) { Cx c = { re, im }; return c; }
static Cx cadd(Cx a, Cx b) { return cx(a.re + b.re, a.im + b.im); }
static Cx csub(Cx a, Cx b) { return cx(a.re - b.re, a.im - b.im); }
static Cx cmul(Cx a, Cx b) { return cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
static Cx cdiv(Cx a, Cx b) {
    double d = b.re * b.re + b.im * b.im;
    return cx((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
}
static double cabs2(Cx a) { return a.re * a.re + a.im * a.im; }

#define NANG 1441 /* 0..180 deg in 0.125 deg steps */
static double mie_i12[NANG]; /* i1+i2 per angle */
static double mie_qext, mie_qsca, mie_g, mie_x;

static void bhmie(double x, double m) {
    int nstop = (int)(x + 4.0 * pow(x, 1.0 / 3.0) + 2.0);
    int nmx = nstop + 15, n, j;
    if ((int)(x * m) + 15 > nmx) nmx = (int)(x * m) + 15;
    Cx* d = malloc(sizeof(Cx) * (nmx + 1));
    Cx* s1 = calloc(NANG, sizeof(Cx));
    Cx* s2 = calloc(NANG, sizeof(Cx));
    double* pi0 = calloc(NANG, sizeof(double));
    double* pi1 = calloc(NANG, sizeof(double));
    double* mu = malloc(NANG * sizeof(double));
    double y = x * m;
    double psi0, psi1, chi0, chi1, qe = 0.0, qs = 0.0, g = 0.0;
    Cx an1 = cx(0, 0), bn1 = cx(0, 0);

    for (j = 0; j < NANG; j++) {
        mu[j] = cos(j * 0.125 * M_PI / 180.0);
        pi1[j] = 1.0;
    }
    /* logarithmic derivative D_n by downward recurrence */
    d[nmx] = cx(0, 0);
    for (n = nmx; n >= 2; n--) {
        Cx ny = cx(n / y, 0);
        d[n - 1] = csub(ny, cdiv(cx(1, 0), cadd(d[n], ny)));
    }
    psi0 = cos(x); psi1 = sin(x);
    chi0 = -sin(x); chi1 = cos(x);
    for (n = 1; n <= nstop; n++) {
        double fn = n;
        double psi = (2 * fn - 1) * psi1 / x - psi0;
        double chi = (2 * fn - 1) * chi1 / x - chi0;
        Cx xi0, xi1, t1, t2, an, bn;
        psi0 = psi1; psi1 = psi;
        chi0 = chi1; chi1 = chi;
        xi0 = cx(psi0, -chi0); xi1 = cx(psi1, -chi1);
        t1 = cadd(cx(d[n].re / m, d[n].im / m), cx(fn / x, 0));
        t2 = cadd(cmul(d[n], cx(m, 0)), cx(fn / x, 0));
        an = cdiv(csub(cmul(t1, cx(psi1, 0)), cx(psi0, 0)),
                  csub(cmul(t1, xi1), xi0));
        bn = cdiv(csub(cmul(t2, cx(psi1, 0)), cx(psi0, 0)),
                  csub(cmul(t2, xi1), xi0));
        qe += (2 * fn + 1) * (an.re + bn.re);
        qs += (2 * fn + 1) * (cabs2(an) + cabs2(bn));
        if (n > 1) {
            double f1 = fn - 1;
            g += (f1 * (f1 + 2) / (f1 + 1)) *
                     (an1.re * an.re + an1.im * an.im + bn1.re * bn.re + bn1.im * bn.im)
               + ((2 * f1 + 1) / (f1 * (f1 + 1))) *
                     (an1.re * bn1.re + an1.im * bn1.im);
        }
        an1 = an; bn1 = bn;
        for (j = 0; j < NANG; j++) {
            double tau = fn * mu[j] * pi1[j] - (fn + 1) * pi0[j];
            double w = (2 * fn + 1) / (fn * (fn + 1));
            s1[j] = cadd(s1[j], cmul(cx(w, 0),
                    cadd(cmul(an, cx(pi1[j], 0)), cmul(bn, cx(tau, 0)))));
            s2[j] = cadd(s2[j], cmul(cx(w, 0),
                    cadd(cmul(an, cx(tau, 0)), cmul(bn, cx(pi1[j], 0)))));
        }
        for (j = 0; j < NANG; j++) {
            double pin = ((2 * fn + 1) * mu[j] * pi1[j] - (fn + 1) * pi0[j]) / fn;
            pi0[j] = pi1[j];
            pi1[j] = pin;
        }
    }
    mie_qext = 2 * qe / (x * x);
    mie_qsca = 2 * qs / (x * x);
    mie_g = 4 * g / (x * x * mie_qsca);
    for (j = 0; j < NANG; j++)
        mie_i12[j] = cabs2(s1[j]) + cabs2(s2[j]);
    mie_x = x;
    free(d); free(s1); free(s2); free(pi0); free(pi1); free(mu);
}

/* phase function p(theta), normalized so that integral over sphere = 4 pi */
static double mie_phase(int j) {
    return 2.0 * mie_i12[j] / (mie_x * mie_x * mie_qsca);
}

/* Henyey-Greenstein forward value, repo-consistent comparison */
static double hg_phase(double cos_theta, double g) {
    double d = 1.0 + g * g - 2.0 * g * cos_theta;
    return (1.0 - g * g) / (4.0 * M_PI * pow(d, 1.5));
}

/* grazing optical depth through a spherical exponential edge:
 * tau = beta * sqrt(2 pi R h) */
static double grazing_tau(double beta, double R, double h) {
    return beta * sqrt(2.0 * M_PI * R * h);
}

/* ---------- self-test + report ---------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    double c, s;
    fresnel_cs(0.0, &c, &s);
    check("fresnel_zero", fabs(c) < 1e-12 && fabs(s) < 1e-12);
    check("diffr_at_edge_is_quarter", fabs(diffr_intensity(0.0) - 0.25) < 1e-6);
    check("diffr_far_is_one", fabs(diffr_intensity(6.0) - 1.0) < 0.1);

    build_grid();
    double peak = 0.0, vpeak = 0.0, v;
    for (v = 0.0; v < 4.0; v += 1e-4) {
        double val = diffr_intensity(v);
        if (val > peak) { peak = val; vpeak = v; }
    }
    check("diffr_peak_13704", peak > 1.36 && peak < 1.38);
    check("diffr_peak_at_1217", vpeak > 1.20 && vpeak < 1.24);

    check("width_grows_with_R", silver_width(LAMBDA, 10.0) > silver_width(LAMBDA, 1.0));
    check("width_grows_with_lambda", silver_width(6.5e-7, EDGE_R) > silver_width(4.5e-7, EDGE_R));

    /* Mie: Rayleigh limit for a small droplet */
    bhmie(0.01, WATER_N);
    double m2 = WATER_N * WATER_N;
    double q_ray = (8.0 / 3.0) * pow(0.01, 4.0) * pow((m2 - 1) / (m2 + 2), 2.0);
    check("mie_rayleigh_limit", fabs(mie_qsca / q_ray - 1.0) < 0.02);

    /* Mie: 10 um water droplet at 550 nm */
    double x = 2.0 * M_PI * DROPLET_R / LAMBDA;
    bhmie(x, WATER_N);
    check("mie_qext_near_2", mie_qext > 1.8 && mie_qext < 2.4);
    check("mie_g_forward", mie_g > 0.7 && mie_g < 0.95);
    double p0 = mie_phase(0);
    double p_hg0 = hg_phase(1.0, 0.85);
    check("mie_p0_exceeds_hg", p0 > p_hg0);

    /* normalization: integral of p over the sphere = 4 pi */
    double norm = 0.0, dtheta = 0.125 * M_PI / 180.0;
    int j;
    for (j = 0; j < NANG; j++) {
        double th = j * dtheta;
        double w = (j == 0 || j == NANG - 1) ? 0.5 : 1.0;
        norm += w * mie_phase(j) * sin(th) * dtheta;
    }
    norm *= 2.0 * M_PI;
    check("mie_phase_normalized", fabs(norm / (4.0 * M_PI) - 1.0) < 0.03);

    /* solar-disk smearing kills the coherent overshoot */
    double fringe_per_rad = sqrt(2.0 * OBS_D / LAMBDA); /* v units per radian at observer */
    double W = (SUN_DIAM / 2.0) * fringe_per_rad;
    double smax = 0.0;
    for (v = -W; v < W + 4.0; v += W / 500.0) {
        double val = smeared_intensity(v, W);
        if (val > smax) smax = val;
    }
    check("smeared_peak_is_one", smax > 0.99 && smax < 1.001);

    /* ---- report ---- */
    double lc = LAMBDA * LAMBDA / DLAMBDA;
    double tau_g = grazing_tau(BETA_CLOUD, EDGE_R, EDGE_H);
    double rim_mie = tau_g * p0 * SUN_OMEGA;
    double rim_hg = tau_g * p_hg0 * SUN_OMEGA;
    double p5 = mie_phase(40); /* 5 deg */
    double peak_total = exp(-tau_g) + rim_mie;
    int jmin = 1;
    for (j = 2; j < 200; j++)
        if (mie_phase(j) > mie_phase(j - 1)) { jmin = j - 1; break; }

    printf("report_lambda_nm=%.0f\n", LAMBDA * 1e9);
    printf("report_edge_R_m=%.1f\n", EDGE_R);
    printf("report_width_sqrt_lambda_R_mm=%.3f\n", silver_width(LAMBDA, EDGE_R) * 1e3);
    printf("report_width_R1_mm=%.3f\n", silver_width(LAMBDA, 1.0) * 1e3);
    printf("report_width_R10_mm=%.3f\n", silver_width(LAMBDA, 10.0) * 1e3);
    printf("report_coherence_length_um=%.3f\n", lc * 1e6);
    printf("report_width_coherence_mm=%.3f\n", silver_width(lc, EDGE_R) * 1e3);
    printf("report_width_px=%.5f\n", silver_width(LAMBDA, EDGE_R) / OBS_D / RAD_PER_PX);
    printf("report_fringe_peak_v=%.4f\n", vpeak);
    printf("report_fringe_peak_I=%.4f\n", peak);
    printf("report_smeared_peak_I=%.4f\n", smax);
    printf("report_mie_x=%.1f\n", mie_x);
    printf("report_mie_qext=%.3f\n", mie_qext);
    printf("report_mie_qsca=%.3f\n", mie_qsca);
    printf("report_mie_g=%.4f\n", mie_g);
    printf("report_mie_p0_per_sr=%.1f\n", p0);
    printf("report_hg_p0_per_sr=%.3f\n", p_hg0);
    printf("report_lobe_first_zero_deg=%.3f\n", jmin * 0.125);
    printf("report_tau_grazing=%.4f\n", tau_g);
    printf("report_rim_mie_over_sun=%.5f\n", rim_mie);
    printf("report_rim_hg_over_sun=%.6f\n", rim_hg);
    printf("report_rim_vs_thin_cloud_5deg=%.1f\n", p0 / p5);
    printf("report_term1_transmittance=%.4f\n", exp(-tau_g));
    printf("report_peak_total_over_sun=%.4f\n", peak_total);
    printf("report_penumbra_px=%.2f\n", SUN_DIAM / RAD_PER_PX);
    printf("report_lobe_width_px=%.1f\n", jmin * 0.125 * M_PI / 180.0 / RAD_PER_PX);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
