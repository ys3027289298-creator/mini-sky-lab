/* eclipse: the two time scales of a total solar eclipse, and the view curve.

   The sky does not fade.  At second contact the last photospheric light is
   gone in a fraction of a second.  What keeps the event readable is the
   observer: the dark-adapted eye keeps gaining sensitivity for minutes.

   Two independent clocks, derived rather than dialled in:

   drop   tau_drop = time for the uncovered solar area to fall one decade
                     (geometric: lune area near internal tangency, divided by
                     the limb sweep rate).
   adapt  tau_adapt = cone dark-adaptation time constant from a reference
                     threshold-vs-time series (Pugh 1975, as digitised in the
                     R package Dark).

   They are ~700:1 apart.  When two scales differ by two orders or more a
   single negative exponential cannot hold both, so the curve is the sum of
   two:  dim(t) = delta*(1-exp(-t/tau_drop))
               + (total-delta)*(1-exp(-t/tau_adapt)).
   The first term is capped at one decade; everything beyond it is spent on
   the adaptation arm.  No single step in the output exceeds delta, which is
   the whole point: a cliff reads as a frame hitch, a decode reads as an eye.
*/
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

/* ---- adopted constants (see tools/derive.py for the derivation) ---- */
#define MOON_SUN_RATIO 1.03125   /* apparent radii; totality ~120 s       */
#define LIMB_RATE      0.5       /* arcsec of limb travel per second       */
#define SUN_RADIUS_AS  960.0     /* apparent solar radius, arcsec          */
#define CORONA_LEVEL   1e-6      /* corona vs photosphere, linear          */
#define TAU_ADAPT_S    96.55     /* 1.609 min, Pugh 1975 cone phase        */
#define DELTA_DECADES  1.0       /* cap on the geometric drop              */
#define TOTAL_DECADES  6.0       /* photosphere -> corona: 1e-6, 6 decades */

/* Pugh (1975) threshold-vs-time, cone phase, digitised.  t in minutes. */
static const struct { double t, y; } cone_ref[] = {
    {0.001, -0.2488}, {0.052, -0.7428}, {0.150, -0.8500}, {0.252, -0.9795},
    {0.404, -1.1479}, {0.679, -0.8168}, {0.942, -1.2683}, {1.211, -1.5488},
    {1.409, -1.4917}, {1.648, -1.3367}, {1.929, -1.6376}, {2.371, -1.7171},
    {2.597, -1.7523}, {3.204, -1.7390}, {3.631, -1.8406}, {4.337, -1.7889},
    {5.050, -1.9244}, {5.641, -1.8259}, {6.458, -1.9187}, {6.710, -1.9907},
    {7.528, -2.0032}, {8.158, -2.0306}, {8.649, -2.0065},
};
#define CONE_N ((int)(sizeof cone_ref / sizeof cone_ref[0]))

/* Exact uncovered fraction of the solar disk at limb clearance g (solar
   radii), for a Moon disk k times the Sun's radius.  Both circles in the
   sky plane, Moon centre offset d = k - 1 + g along one axis. */
static double uncovered_fraction(double k, double g) {
    double d = k - 1.0 + g;
    double a1, a2, lens;
    if (d >= k + 1.0) return 1.0;
    if (d <= fabs(k - 1.0)) return k > 1.0 ? 0.0 : 1.0;
    a1 = acos((d * d + 1.0 - k * k) / (2.0 * d));
    a2 = acos((d * d + k * k - 1.0) / (2.0 * d * k));
    lens = a1 + k * k * a2
         - 0.5 * sqrt((-d + k + 1.0) * (d + k - 1.0)
                      * (d - k + 1.0) * (d + k + 1.0));
    return (M_PI - lens) / M_PI;
}

/* Lune near internal tangency: A = c_A * g^(3/2).
   c_A = (4/(3 pi)) sqrt(2k/(k-1)), from the half-contact expansion. */
static double lune_coefficient(double k) {
    return (4.0 / (3.0 * M_PI)) * sqrt(2.0 * k / (k - 1.0));
}

/* clearance at which the photosphere has fallen to `level` of full.
   The lune law overpredicts by 14% at g=1e-2 and 1.5% at g=1e-3, but the
   corona level sits at g ~ 4e-5, where the error is under 0.1%. */
static double clearance_at(double k, double level) {
    double c_a = lune_coefficient(k);
    return pow(level / c_a, 2.0 / 3.0);
}

/* Drop time scale: the last decade of photospheric light, expressed as an
   exponential constant.  t = (g10 - g1) * rho / v  is the sweep duration;
   tau = t / ln(10) makes the log-linear segment match in slope. */
static int drop_timescale(double k, double rate, double* tau, double* t_contact) {
    double g1, g10, dt;
    if (k <= 1.0 || rate <= 0.0) return -1;
    g1  = clearance_at(k, CORONA_LEVEL);
    g10 = clearance_at(k, 10.0 * CORONA_LEVEL);
    dt = (g10 - g1) * SUN_RADIUS_AS / rate;
    *t_contact = dt;
    *tau = dt / log(10.0);
    return 0;
}

/* Fit the cone exponential y = CT + CC exp(-t/tau) to the reference series.
   Variable projection: for each tau the linear pair is a 2x2 solve, so the
   search is one-dimensional.  This is the step that stops tau_adapt from
   being invented. */
static int fit_adaptation(double t_lo, double t_hi, double* tau) {
    double best_rss = INFINITY, best_tau = 0.0;
    int i, step, n = 0;
    for (i = 0; i < CONE_N; i++)
        if (cone_ref[i].t >= t_lo && cone_ref[i].t <= t_hi) n++;
    if (n < 3) return -1;

    for (step = 1; step <= 400000; step++) {
        double tau_try = 0.2 + 4.8 * step / 400000.0;
        double sy = 0.0, se = 0.0, see = 0.0, sey = 0.0, det, cc, ct, rss = 0.0;
        for (i = 0; i < CONE_N; i++) {
            double e;
            if (cone_ref[i].t < t_lo || cone_ref[i].t > t_hi) continue;
            e = exp(-cone_ref[i].t / tau_try);
            sy += cone_ref[i].y;
            se += e;
            see += e * e;
            sey += e * cone_ref[i].y;
        }
        det = n * see - se * se;
        if (fabs(det) < 1e-15) continue;
        cc = (n * sey - se * sy) / det;
        ct = (sy - cc * se) / n;
        for (i = 0; i < CONE_N; i++) {
            double e, r;
            if (cone_ref[i].t < t_lo || cone_ref[i].t > t_hi) continue;
            e = exp(-cone_ref[i].t / tau_try);
            r = ct + cc * e - cone_ref[i].y;
            rss += r * r;
        }
        if (rss < best_rss) { best_rss = rss; best_tau = tau_try; }
    }
    *tau = best_tau;
    return 0;
}

/* Is one exponential enough?  Rule: only when the two scales are within
   a factor of 100.  Otherwise the fast arm would have to reproduce a
   curve whose slow arm is still moving long after it has finished. */
static int needs_two_exponentials(double tau_drop, double tau_adapt) {
    double ratio = tau_adapt > tau_drop ? tau_adapt / tau_drop
                                        : tau_drop / tau_adapt;
    return ratio >= 100.0;
}

/* Visible fraction of the pre-eclipse sky, 0..1.
   dim is in decades, split between the two arms. */
static double eclipse_curve(double t, double tau_drop, double tau_adapt,
                            double delta, double total) {
    double fast, slow;
    if (t < 0.0) return 1.0;
    fast = delta * (1.0 - exp(-t / tau_drop));
    slow = (total - delta) * (1.0 - exp(-t / tau_adapt));
    return pow(10.0, -(fast + slow));
}

/* largest single-frame jump in visible fraction, for a given frame step */
static double max_frame_step(double dt_frame, double tau_drop, double tau_adapt,
                             double delta, double total) {
    double t, worst = 0.0;
    for (t = 0.0; t < 300.0; t += 0.005) {
        double jump = fabs(eclipse_curve(t, tau_drop, tau_adapt, delta, total)
                         - eclipse_curve(t + dt_frame, tau_drop, tau_adapt,
                                         delta, total));
        if (jump > worst) worst = jump;
    }
    return worst;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    double tau_drop, t_contact, tau_adapt, ratio, delta, total, step;

    /* ---- geometry ---- */
    check("lune_exact_at_small_g",
          fabs(uncovered_fraction(1.03, 1e-6)
               / (lune_coefficient(1.03) * pow(1e-6, 1.5)) - 1.0) < 1e-4);
    check("uncovered_full_at_external_tangency",
          fabs(uncovered_fraction(MOON_SUN_RATIO, 2.1) - 1.0) < 1e-12);
    check("uncovered_zero", uncovered_fraction(1.03, 0.0) == 0.0);
    check("lune_monotone",
          uncovered_fraction(1.03, 1e-4) > uncovered_fraction(1.03, 1e-5));

    check("drop_ok", drop_timescale(MOON_SUN_RATIO, LIMB_RATE,
                                    &tau_drop, &t_contact) == 0);
    check("drop_under_second", tau_drop > 0.0 && tau_drop < 1.0);
    check("drop_scales_with_rate",
          drop_timescale(MOON_SUN_RATIO, 2.0 * LIMB_RATE, &step, &t_contact) == 0
          && step < tau_drop);
    check("bad_ratio", drop_timescale(1.0, LIMB_RATE, &step, &t_contact) == -1);

    /* ---- adaptation ---- */
    check("adapt_fit_ok", fit_adaptation(0.0, 8.7, &tau_adapt) == 0);
    check("adapt_matches_reference", fabs(tau_adapt * 60.0 - TAU_ADAPT_S) / TAU_ADAPT_S < 0.2);
    check("adapt_in_minutes", tau_adapt > 0.8 && tau_adapt < 2.5);
    check("adapt_needs_points", fit_adaptation(20.0, 21.0, &step) == -1);

    /* ---- the two-scale decision ---- */
    ratio = TAU_ADAPT_S / tau_drop;
    check("scales_apart", ratio > 100.0);
    check("two_exponentials", needs_two_exponentials(tau_drop, TAU_ADAPT_S) == 1);
    check("one_exponential_when_close",
          needs_two_exponentials(1.0, 50.0) == 0);

    /* ---- the curve ---- */
    delta = DELTA_DECADES;
    total = TOTAL_DECADES;
    check("starts_bright", fabs(eclipse_curve(0.0, tau_drop, TAU_ADAPT_S,
                                              delta, total) - 1.0) < 1e-12);
    check("cap_holds_through_drop",
          -log10(eclipse_curve(0.5, tau_drop, TAU_ADAPT_S, delta, total)) < 1.1 * delta);
    check("cap_arrives_inside_one_second",
          -log10(eclipse_curve(0.5, tau_drop, TAU_ADAPT_S, delta, total))
          > 0.95 * delta);
    check("keeps_fading_after_minute",
          eclipse_curve(60.0, tau_drop, TAU_ADAPT_S, delta, total)
          < eclipse_curve(10.0, tau_drop, TAU_ADAPT_S, delta, total));
    check("reaches_floor",
          fabs(eclipse_curve(1e7, tau_drop, TAU_ADAPT_S, delta, total)
               - pow(10.0, -total)) < 1e-9);
    check("monotone", eclipse_curve(5.0, tau_drop, TAU_ADAPT_S, delta, total)
                    < eclipse_curve(4.0, tau_drop, TAU_ADAPT_S, delta, total));

    /* The complaint this module exists to answer: at 60 fps, does any frame
       hand the player most of the light in one step?  With the split no
       frame loses more than ~24% of the visible value; without it, one frame
       takes 80%, which reads as a stall. */
    step = max_frame_step(1.0 / 60.0, tau_drop, TAU_ADAPT_S, delta, total);
    check("frame_step_bounded", step < 0.30);
    /* without the split, the same frame would hand the whole 4.3 decades
       to the fast arm: more than half the light gone between two frames */
    step = max_frame_step(1.0 / 60.0, tau_drop, tau_drop, total, total);
    check("frame_step_would_read_as_hitch", step > 0.40);

    printf("tau_drop_s=%.4f\n", tau_drop);
    printf("tau_adapt_s=%.2f\n", TAU_ADAPT_S);
    printf("ratio=%.0f\n", ratio);
    printf("delta_decades=%.1f\n", delta);
    printf("total_decades=%.1f\n", total);
    printf("curve=double\n");
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
