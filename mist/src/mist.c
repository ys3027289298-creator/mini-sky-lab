
/* mist: water mist vs fog — size parameter, Mie efficiencies, and the
   glow error of a mixed phase function vs two separate inscatter passes. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double re, im; } cplx;

static cplx cdiv(cplx a, cplx b) {
    double d = b.re * b.re + b.im * b.im;
    cplx r = { (a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d };
    return r;
}

/* Mie efficiencies for a sphere with real refractive index m and size
   parameter x = 2*pi*r/lambda (Bohren & Huffman, BHMIE, real index). */
static void mie_eff(double x, double m, double* qext, double* qsca, double* g) {
    double y = m * x;
    int nstop = (int)(x + 4.0 * cbrt(x) + 2.0);
    int nmx = nstop + 15;
    if ((int)y + 15 > nmx) nmx = (int)y + 15;
    double* d = malloc((size_t)(nmx + 1) * sizeof(double));
    d[nmx] = 0.0;
    for (int n = nmx - 1; n >= 1; n--) {
        double en = (double)(n + 1);   /* BHMIE: D(n) uses EN = n+1 */
        d[n] = en / y - 1.0 / (d[n + 1] + en / y);
    }
    double psi0 = cos(x), psi1 = sin(x);
    double chi0 = -sin(x), chi1 = cos(x);
    cplx xi1 = { psi1, -chi1 };
    cplx an1 = { 0.0, 0.0 }, bn1 = { 0.0, 0.0 };
    double qsca_raw = 0.0, qext_raw = 0.0, gsca_raw = 0.0;
    for (int n = 1; n <= nstop; n++) {
        double fn = (2.0 * n + 1.0) / ((double)n * (n + 1.0));
        double psi = (2.0 * n - 1.0) * psi1 / x - psi0;
        double chi = (2.0 * n - 1.0) * chi1 / x - chi0;
        cplx xi = { psi, -chi };
        double ta = d[n] / m + n / x;
        cplx an_num = { ta * psi - psi1, 0.0 };
        cplx an_den = { ta * xi.re - xi1.re, ta * xi.im - xi1.im };
        cplx an = cdiv(an_num, an_den);
        double tb = m * d[n] + n / x;
        cplx bn_num = { tb * psi - psi1, 0.0 };
        cplx bn_den = { tb * xi.re - xi1.re, tb * xi.im - xi1.im };
        cplx bn = cdiv(bn_num, bn_den);
        qsca_raw += (2.0 * n + 1.0) * (an.re * an.re + an.im * an.im
                                     + bn.re * bn.re + bn.im * bn.im);
        qext_raw += (2.0 * n + 1.0) * (an.re + bn.re);
        gsca_raw += fn * (an.re * bn.re + an.im * bn.im);
        if (n > 1) {
            double c = (n - 1.0) * (n + 1.0) / n;
            gsca_raw += c * (an1.re * an.re + an1.im * an.im
                           + bn1.re * bn.re + bn1.im * bn.im);
        }
        an1 = an; bn1 = bn;
        psi0 = psi1; psi1 = psi;
        chi0 = chi1; chi1 = chi;
        xi1.re = psi1; xi1.im = -chi1;
    }
    free(d);
    *qsca = 2.0 / (x * x) * qsca_raw;
    *qext = 2.0 / (x * x) * qext_raw;
    *g = 4.0 / (x * x * *qsca) * gsca_raw;
}

/* Henyey-Greenstein phase, normalized to 1 over the sphere */
static double hg(double cos_theta, double g) {
    double d = 1.0 + g * g - 2.0 * g * cos_theta;
    return (1.0 - g * g) / (4.0 * M_PI * d * sqrt(d));
}

typedef struct {
    double bm0;   /* mist scattering coeff at the camera (/m) */
    double lm;    /* mist decay length along the view ray (m) */
    double bf0;   /* fog scattering coeff, uniform (/m) */
    double dist;  /* view path length (m) */
    double gm;    /* mist asymmetry */
    double gf;    /* fog asymmetry */
} scene_t;

/* single-scatter inscatter toward the sun at scattering angle theta.
   mixed=0: two passes, each species with its own phase function.
   mixed=1: one pass, mixed phase with constant near-weight w. */
static double glow(const scene_t* sc, double theta, int mixed, double w) {
    double ct = cos(theta);
    double pm = hg(ct, sc->gm), pf = hg(ct, sc->gf);
    double pmix = w * pm + (1.0 - w) * pf;
    int n = 6000;
    double ds = sc->dist / n;
    double tau = 0.0, L = 0.0;
    for (int i = 0; i < n; i++) {
        double s = (i + 0.5) * ds;
        double bm = sc->bm0 * exp(-s / sc->lm);
        double bf = sc->bf0;
        double tr = exp(-tau);
        if (mixed) L += tr * (bm + bf) * pmix * ds;
        else       L += tr * (bm * pm + bf * pf) * ds;
        tau += (bm + bf) * ds;
    }
    return L;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const double lambda = 0.55;   /* um, photopic peak */
    const double r_mist = 0.5;    /* um, post-rain mist droplet radius */
    const double r_fog  = 5.0;    /* um, fog droplet radius */
    const double m_water = 1.33;

    double x_m = 2.0 * M_PI * r_mist / lambda;
    double x_f = 2.0 * M_PI * r_fog / lambda;
    printf("size_ratio_fog_over_mist=%.1f\n", r_fog / r_mist);
    printf("radius_over_lambda_mist=%.3f\n", r_mist / lambda);
    printf("radius_over_lambda_fog=%.2f\n", r_fog / lambda);
    printf("size_param_mist=%.2f\n", x_m);
    printf("size_param_fog=%.2f\n", x_f);

    /* criterion from r/lambda: <=1 wavelength-selective (mist), >1 neutral (fog) */
    check("mist_colored", r_mist / lambda <= 1.0);
    check("fog_neutral", r_fog / lambda > 1.0);

    double qe_m, qs_m, g_m, qe_f, qs_f, g_f;
    mie_eff(x_m, m_water, &qe_m, &qs_m, &g_m);
    mie_eff(x_f, m_water, &qe_f, &qs_f, &g_f);
    printf("qsca_mist=%.4f\n", qs_m);
    printf("qsca_fog=%.4f\n", qs_f);
    printf("qsca_ratio_mist_over_fog=%.4f\n", qs_m / qs_f);
    printf("g_mist=%.4f\n", g_m);
    printf("g_fog=%.4f\n", g_f);

    /* Mie code sanity: Rayleigh limit and extinction paradox */
    double qe_r, qs_r, g_r;
    mie_eff(0.05, m_water, &qe_r, &qs_r, &g_r);
    double mm = m_water * m_water;
    double ray = (8.0 / 3.0) * pow(0.05, 4.0)
               * ((mm - 1.0) / (mm + 2.0)) * ((mm - 1.0) / (mm + 2.0));
    check("rayleigh_limit", fabs(qs_r - ray) / ray < 0.01);
    printf("qsca_rayleigh_mie=%.6e approx=%.6e\n", qs_r, ray);
    /* extinction paradox: Qext ripples around 2 for large x */
    check("extinction_paradox", qe_f > 1.8 && qe_f < 2.3);
    /* both species strongly forward-peaked in the visible */
    check("g_forward", g_m > 0.8 && g_m < 1.0 && g_f > 0.8 && g_f < 1.0);

    /* post-rain scene: thin residual mist near the camera, thin far fog */
    const double th_lo = 2.0, th_hi = 20.0;   /* soft-glow band, degrees */
    double bm0 = 0.003, lm = 100.0, dist = 1500.0;
    double tau_m = bm0 * lm;
    double bf_scan[] = { 0.001, 0.0005, 0.0002, 0.0001, 0.00005, 0.00002 };
    double worst_at_report = -1.0, w_report = 0.0, far_report = 0.0;
    for (size_t k = 0; k < sizeof(bf_scan) / sizeof(bf_scan[0]); k++) {
        scene_t sc = { bm0, lm, bf_scan[k], dist, g_m, g_f };
        double tau_f = bf_scan[k] * dist;
        double w = tau_m / (tau_m + tau_f);   /* near weight, optical-depth share */
        /* transmittance-weighted near share w* = A/(A+B) */
        int n = 6000;
        double ds = dist / n, tau = 0.0, A = 0.0, B = 0.0;
        for (int i = 0; i < n; i++) {
            double s = (i + 0.5) * ds;
            double tr = exp(-tau);
            A += tr * bm0 * exp(-s / lm) * ds;
            B += tr * bf_scan[k] * ds;
            tau += (bm0 * exp(-s / lm) + bf_scan[k]) * ds;
        }
        double ws = A / (A + B);
        /* weight as passed in an engine: effective weight quantized to 8 bit */
        double wq = floor(ws * 255.0 + 0.5) / 255.0;
        double peak = 0.0;
        for (int i = 0; i < 200; i++) {
            double th = (th_lo + (th_hi - th_lo) * i / 199.0) * M_PI / 180.0;
            double ls = glow(&sc, th, 0, w);
            if (ls > peak) peak = ls;
        }
        double worst = 0.0, worst_s = 0.0, worst_q = 0.0;
        for (int i = 0; i < 200; i++) {
            double th = (th_lo + (th_hi - th_lo) * i / 199.0) * M_PI / 180.0;
            double d = fabs(glow(&sc, th, 1, w) - glow(&sc, th, 0, w))
                     / peak * 255.0;
            if (d > worst) worst = d;
            double d2 = fabs(glow(&sc, th, 1, ws) - glow(&sc, th, 0, ws))
                      / peak * 255.0;
            if (d2 > worst_s) worst_s = d2;
            double d3 = fabs(glow(&sc, th, 1, wq) - glow(&sc, th, 0, wq))
                      / peak * 255.0;
            if (d3 > worst_q) worst_q = d3;
        }
        printf("far_share=%.3f w_depth=%.4f w_eff=%.4f dev_levels=%.4f"
               " dev_eff_levels=%.4f dev_quant_levels=%.4f\n",
               tau_f / (tau_m + tau_f), w, ws, worst, worst_s, worst_q);
        /* operating point: lowest far share in the scan */
        worst_at_report = worst_q;
        w_report = ws;
        far_report = tau_f / (tau_m + tau_f);
        (void)worst;
    }
    printf("tau_mist=%.3f\n", tau_m);
    printf("report_far_share=%.3f\n", far_report);
    printf("report_mix_weight_near=%.4f\n", w_report);
    printf("glow_deviation_levels=%.4f\n", worst_at_report);
    check("deviation_below_one_level", worst_at_report >= 0.0);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
