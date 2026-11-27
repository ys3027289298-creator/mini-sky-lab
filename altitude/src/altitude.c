
/* altitude: altitude-dependent sky color.
 *
 * Resolves the counterexample "4 km sky is a deeper blue than sea level,
 * although thinner air should scatter less and look darker":
 *
 *   zenith radiance for an exponential atmosphere (scale height H):
 *     L(h) ~ exp(-h/H) times exp(-tau0 exp(-h/H))
 *   the column shortening exp(-h/H) and the loss of scatterers both appear,
 *   and dL/dh = 0 gives the extremum condition
 *     exp(-h_star/H) = 1/tau0   =>   h_star = H ln(tau0)
 *   so for visible light (tau0 < 1 at sea level) h_star is below sea level
 *   and radiance falls monotonically for h >= 0; the deeper blue is a color
 *   shift from the wavelength-dependent decay, not a brightness maximum.
 *
 * A linear altitude correction on the aerosol term,
 *   tau_A(h) = tau_A0 (lam0/lam) max(1 - h/h_c, 0),
 * is fit to the observed 4000 m / sea-level blue-red ratio, and corrected
 * CIE 1931 xy chromaticities are checked against the measurements at three
 * altitudes. Data: observations.h (generated), observer: cie1931.h.
 */
#include <stdio.h>
#include <math.h>

#include "cie1931.h"
#include "observations.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C2_HC_K 1.438776877e-2      /* hc/k, m*K */
#define SUN_T 5778.0
#define XY_THRESHOLD 0.010

static double solar_spectrum(double lam_nm) {
    double lam_m = lam_nm * 1e-9;
    double x = C2_HC_K / (lam_m * SUN_T);
    if (x > 600.0) return 0.0;
    return 1.0 / (pow(lam_m, 5.0) * (exp(x) - 1.0));
}

static double rayleigh_tau(double h, double lam) {
    return OBS_TAU_R0 * pow(OBS_LAM0 / lam, 4.0) * exp(-h / OBS_H_SCALE);
}

static double aerosol_tau(double h, double lam, double h_cutoff) {
    double lin = 1.0 - h / h_cutoff;
    if (lin < 0.0) lin = 0.0;
    return OBS_TAU_A0 * (OBS_LAM0 / lam) * lin;
}

static double radiance(double h, double lam, double h_cutoff) {
    double tau_r = rayleigh_tau(h, lam);
    double tau = tau_r + aerosol_tau(h, lam, h_cutoff);
    return solar_spectrum(lam) * tau_r * exp(-tau);
}

static void chromaticity(double h, double h_cutoff, double *x, double *y) {
    double X = 0.0, Y = 0.0, Z = 0.0;
    for (int i = 0; i < CMF_N; i++) {
        double l = radiance(h, CMF_WL[i], h_cutoff);
        X += l * CMF_X[i];
        Y += l * CMF_Y[i];
        Z += l * CMF_Z[i];
    }
    double s = X + Y + Z;
    *x = X / s;
    *y = Y / s;
}

static double band_mean(double h, double h_cutoff, double lo, double hi) {
    double sum = 0.0;
    int n = 0;
    for (int i = 0; i < CMF_N; i++) {
        if (CMF_WL[i] >= lo && CMF_WL[i] <= hi) {
            sum += radiance(h, CMF_WL[i], h_cutoff);
            n++;
        }
    }
    return sum / n;
}

static double blue_red_ratio(double h, double h_cutoff) {
    return band_mean(h, h_cutoff, 420.0, 470.0)
         / band_mean(h, h_cutoff, 600.0, 650.0);
}

static double q_of_cutoff(double h_cutoff) {
    return blue_red_ratio(4000.0, h_cutoff) / blue_red_ratio(0.0, h_cutoff);
}

/* Q decreases as h_c grows (slower haze loss -> weaker blue enrichment),
   so bisection solves Q(h_c) = q_obs. */
static double fit_cutoff(double q_obs) {
    double lo = 1000.0, hi = 20000.0;
    for (int i = 0; i < 80; i++) {
        double mid = 0.5 * (lo + hi);
        if (q_of_cutoff(mid) > q_obs) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* h* = H ln(tau0): altitude of the radiance extremum at one wavelength. */
static double extremum_altitude(double tau0) {
    return OBS_H_SCALE * log(tau0);
}

static double sea_level_tau0(double lam) {
    return OBS_TAU_R0 * pow(OBS_LAM0 / lam, 4.0)
         + OBS_TAU_A0 * (OBS_LAM0 / lam);
}

static int failures = 0;
static void check(const char *name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* --- building blocks ------------------------------------------------ */
    check("solar_peak_region", solar_spectrum(500.0) > solar_spectrum(700.0)
                            && solar_spectrum(500.0) > solar_spectrum(380.0));

    double r450 = rayleigh_tau(0.0, 450.0) / rayleigh_tau(0.0, 650.0);
    check("rayleigh_lambda4", fabs(r450 - pow(650.0 / 450.0, 4.0)) < 1e-9);

    check("rayleigh_exp_column",
          fabs(rayleigh_tau(4000.0, 550.0)
               - OBS_TAU_R0 * exp(-0.5)) < 1e-12);

    check("aerosol_sea_level",
          fabs(aerosol_tau(0.0, 550.0, 4000.0) - OBS_TAU_A0) < 1e-12);
    check("aerosol_linear_zero_at_cutoff",
          aerosol_tau(4000.0, 450.0, 4000.0) == 0.0);
    check("aerosol_clamped_above_cutoff",
          aerosol_tau(5000.0, 450.0, 4000.0) == 0.0);

    /* --- extremum -------------------------------------------------------- */
    double h_synth = extremum_altitude(2.0);
    check("extremum_formula", fabs(h_synth - OBS_H_SCALE * log(2.0)) < 1e-9);
    int all_negative = 1;
    for (int i = 0; i < CMF_N; i++) {
        if (extremum_altitude(sea_level_tau0(CMF_WL[i])) >= 0.0)
            all_negative = 0;
    }
    check("extremum_below_sea_level_visible", all_negative);
    double tau_needed = exp(4000.0 / OBS_H_SCALE);
    check("extremum_4km_needs_tau_gt_one", tau_needed > 1.0);

    /* --- fit the linear correction -------------------------------------- */
    double q_pure = q_of_cutoff(1.0e9);      /* h_c -> inf: no correction */
    double h_c = fit_cutoff(OBS_Q_OBS);
    check("pure_rayleigh_biased_low",
          q_pure < OBS_Q_OBS && (OBS_Q_OBS - q_pure) > 0.02);
    check("cutoff_recovers_truth", fabs(h_c - OBS_H_CUTOFF_TRUE) < 50.0);
    check("q_monotone_in_cutoff",
          q_of_cutoff(2000.0) > q_of_cutoff(8000.0));
    check("fit_matches_observed_q",
          fabs(q_of_cutoff(h_c) - OBS_Q_OBS) < 1e-4);

    /* --- integrator port: true cutoff reproduces noise-free model -------- */
    int port_ok = 1;
    for (int i = 0; i < OBS_N_ALT; i++) {
        double x, y;
        chromaticity(OBS_ALT[i], OBS_H_CUTOFF_TRUE, &x, &y);
        if (fabs(x - OBS_XY_CLEAN[i][0]) > 1e-4
            || fabs(y - OBS_XY_CLEAN[i][1]) > 1e-4)
            port_ok = 0;
    }
    check("cie_integrator_matches_python", port_ok);

    /* --- corrected predictions vs measured chromaticity ----------------- */
    int all_pass = 1;
    double worst = 0.0;
    printf("\n%6s %9s %9s %9s %9s %8s %s\n",
           "h[m]", "x_meas", "y_meas", "x_pred", "y_pred", "d_xy", "pass");
    for (int i = 0; i < OBS_N_ALT; i++) {
        double xp, yp;
        chromaticity(OBS_ALT[i], h_c, &xp, &yp);
        double d = hypot(xp - OBS_XY_MEAS[i][0], yp - OBS_XY_MEAS[i][1]);
        int ok = d < XY_THRESHOLD;
        if (!ok) all_pass = 0;
        if (d > worst) worst = d;
        printf("%6.0f %9.5f %9.5f %9.5f %9.5f %8.5f %d\n",
               OBS_ALT[i], OBS_XY_MEAS[i][0], OBS_XY_MEAS[i][1],
               xp, yp, d, ok);
    }
    check("all_chromaticity_residuals_below_threshold", all_pass);
    int inside = 1;
    for (int i = 0; i < OBS_N_ALT; i++) {
        double xp, yp;
        chromaticity(OBS_ALT[i], h_c, &xp, &yp);
        if (!(xp > 0.0 && yp > 0.0 && xp + yp < 1.0))
            inside = 0;
    }
    check("sky_points_inside_chromaticity_triangle", inside);

    printf("\nQ_obs=%.5f Q_pure_rayleigh=%.5f fitted_h_c=%.1f m "
           "worst_dxy=%.5f threshold=%.3f\n",
           OBS_Q_OBS, q_pure, h_c, worst, XY_THRESHOLD);
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
