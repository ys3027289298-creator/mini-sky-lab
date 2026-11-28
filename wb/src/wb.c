
/* wb: sky-fraction-driven auto white balance.
   cast(mired) = sky_frac * delta_mired.
   white balance tracks a smoothed sky fraction, and locks
   when the smoothed fraction falls below the lock threshold. */
#include <stdio.h>
#include <math.h>

/* mired = 1e6 / kelvin: the linear unit for white balance */
static float cct_mired(float kelvin) {
    if (kelvin <= 0.0f) return -1.0f;
    return 1e6f / kelvin;
}

/* color cast induced by the sky occupying frac of the frame */
static float wb_cast(float sky_frac, float delta_mired) {
    if (sky_frac < 0.0f || sky_frac > 1.0f || delta_mired < 0.0f) return -1.0f;
    return sky_frac * delta_mired;
}

/* one-pole smoother step: track instantaneous frac with time constant tau */
static float wb_smooth(float f_hat, float f, float dt, float tau) {
    if (tau <= 0.0f || dt < 0.0f) return -1.0f;
    float alpha = 1.0f - expf(-dt / tau);
    return f_hat + (f - f_hat) * alpha;
}

/* lock threshold: fraction whose cast equals the perceptible drift eps.
   below this the sky pulls the average by less than 1 JND, so the
   white balance can freeze without a visible jump. */
static float wb_lock_frac(float eps_mired, float delta_mired) {
    if (eps_mired <= 0.0f || delta_mired <= 0.0f) return -1.0f;
    return eps_mired / delta_mired;
}

/* lower bound on tau: a pan swinging the fraction with amplitude A at
   angular rate omega must be attenuated until its cast wobble < eps.
   with r = A*omega this is tau_min ~ delta*A^2 / (eps*r). */
static float wb_tau_min(float eps_mired, float delta_mired, float amp, float omega) {
    if (eps_mired <= 0.0f || omega <= 0.0f) return -1.0f;
    float x = delta_mired * amp / eps_mired;
    if (x <= 1.0f) return 0.0f;
    return sqrtf(x * x - 1.0f) / omega;
}

/* upper bound on tau: entering a cave, the smoothed fraction must fall
   from f_out to the lock threshold within the typical entry time t_cave */
static float wb_tau_max(float eps_mired, float delta_mired, float f_out, float t_cave) {
    if (f_out <= 0.0f || t_cave <= 0.0f) return -1.0f;
    float ratio = delta_mired * f_out / eps_mired;
    if (ratio <= 1.0f) return 0.0f;
    return t_cave / logf(ratio);
}

/* residual cast wobble of a pan after smoothing */
static float wb_pan_drift(float delta_mired, float amp, float omega, float tau) {
    if (tau <= 0.0f) return -1.0f;
    float wt = omega * tau;
    return delta_mired * amp / sqrtf(1.0f + wt * wt);
}

/* time for the smoothed fraction to decay from f0 to f1 */
static float wb_settle_time(float f0, float f1, float tau) {
    if (f0 <= 0.0f || f1 <= 0.0f || f1 >= f0 || tau <= 0.0f) return -1.0f;
    return tau * logf(f0 / f1);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* sky 10000K vs ground 5500K */
    float delta = cct_mired(5500.0f) - cct_mired(10000.0f);
    const float eps = 5.0f;      /* perceptible drift, ~1 JND in mired */
    const float amp = 0.4f;      /* fraction swing of a look up/down */
    const float omega = 4.0f;    /* rad/s, ~0.8s half-period head turn */
    const float f_out = 0.6f;    /* sky fraction just outside a cave */
    const float t_cave = 4.0f;   /* typical cave-entry duration, s */

    check("mired_linear", fabsf(cct_mired(5000.0f) - 200.0f) < 1e-3f);
    check("delta_mired", fabsf(delta - 81.8182f) < 1e-3f);
    check("cast_product", fabsf(wb_cast(0.5f, 80.0f) - 40.0f) < 1e-6f);
    check("bad_cast", wb_cast(1.5f, 80.0f) < 0.0f);

    /* lock threshold: ~6% of the frame */
    float f_lock = wb_lock_frac(eps, delta);
    check("lock_frac", fabsf(f_lock - 0.0611f) < 1e-3f);
    check("lock_cast_is_jnd", fabsf(wb_cast(f_lock, delta) - eps) < 1e-3f);

    /* the window: tau_min < tau_max, narrow, so take the geometric mean */
    float tmin = wb_tau_min(eps, delta, amp, omega);
    float tmax = wb_tau_max(eps, delta, f_out, t_cave);
    check("tau_min_value", fabsf(tmin - 1.617f) < 1e-2f);
    check("tau_max_value", fabsf(tmax - 1.751f) < 1e-2f);
    check("window_nonempty", tmin < tmax);
    float tau = sqrtf(tmin * tmax);
    check("tau_mid", tau > tmin && tau < tmax && fabsf(tau - 1.683f) < 1e-2f);

    /* drift amounts at the chosen tau */
    float drift = wb_pan_drift(delta, amp, omega, tau);
    check("pan_drift_under_jnd", drift > 0.0f && drift < eps);
    check("pan_drift_value", fabsf(drift - 4.81f) < 5e-2f);
    float t_lock = wb_settle_time(f_out, f_lock, tau);
    check("lock_within_cave_entry", t_lock > 0.0f && t_lock < t_cave);
    check("lock_time_value", fabsf(t_lock - 3.84f) < 5e-2f);

    /* simulation agrees with the closed form: 60Hz, fraction 0.6 -> 0 */
    float f_hat = f_out;
    float dt = 1.0f / 60.0f;
    float t = 0.0f;
    while (f_hat > f_lock && t < t_cave) {
        f_hat = wb_smooth(f_hat, 0.0f, dt, tau);
        t += dt;
    }
    check("sim_locks_in_time", f_hat <= f_lock && t < t_cave);

    /* smoother converges and rejects bad input */
    f_hat = 0.0f;
    for (int i = 0; i < 2000; i++) f_hat = wb_smooth(f_hat, 0.5f, dt, tau);
    check("smooth_converges", fabsf(f_hat - 0.5f) < 1e-3f);
    check("bad_smooth", wb_smooth(0.0f, 0.5f, dt, 0.0f) < 0.0f);
    check("bad_tau_min", wb_tau_min(0.0f, delta, amp, omega) < 0.0f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
