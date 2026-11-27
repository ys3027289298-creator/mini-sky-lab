#!/usr/bin/env python3
"""Analytic extremum, linear altitude-correction fit, chromaticity residuals.

Consumes tools/observations.json (the "measurements") and writes
tools/fit.json (fitted correction slope, residual table, pass/fail).

Run: python3 -I tools/fit_correction.py   (from the altitude/ directory,
or anywhere -- the script locates its own directory).
"""

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cie1931 import CMF
from gen_observations import (
    H_SCALE, LAM0, TAU_R0, TAU_A0, ALTS,
    rayleigh_tau, aerosol_tau, solar_spectrum, chromaticity,
)

# chromaticity acceptance threshold: Euclidean distance in CIE xy
XY_THRESHOLD = 0.010


def radiance_with_hc(h, lam, h_cutoff):
    """Same physics as the generator, but with a free linear cutoff h_c."""
    tau_r = rayleigh_tau(h, lam)
    lin = max(1.0 - h / h_cutoff, 0.0)
    tau_a = TAU_A0 * (LAM0 / lam) * lin
    return solar_spectrum(lam) * tau_r * math.exp(-(tau_r + tau_a))


def blue_red_ratio(h, h_cutoff):
    def band(lo, hi):
        vals = [radiance_with_hc(h, lam, h_cutoff)
                for lam, *_ in CMF if lo <= lam <= hi]
        return sum(vals) / len(vals)
    return band(420, 470) / band(600, 650)


def q_model(h_cutoff):
    return blue_red_ratio(4000.0, h_cutoff) / blue_red_ratio(0.0, h_cutoff)


def fit_h_cutoff(q_obs):
    """Bisection: Q is monotone in the cutoff; solve Q(h_c) = Q_obs."""
    lo, hi = 1000.0, 20000.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if q_model(mid) > q_obs:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def sea_level_tau0(lam):
    """Total sea-level zenith optical depth at wavelength lam."""
    return TAU_R0 * (LAM0 / lam) ** 4 + TAU_A0 * (LAM0 / lam)


def extremum_altitude(lam):
    """h* maximizing L(h) = C e^{-h/H} exp(-tau0 e^{-h/H}).

    d/dh [-h/H - tau0 e^{-h/H}] = 0  =>  e^{-h*/H} = 1/tau0
    =>  h* = H ln(tau0).  Interior (h* > 0) only when tau0 > 1.
    """
    tau0 = sea_level_tau0(lam)
    return H_SCALE * math.log(tau0), tau0


def main():
    obs = json.load(open(os.path.join(HERE, "observations.json")))
    q_obs = obs["Q_obs_4000_over_0"]

    # --- counterexample baseline: no altitude correction (pure Rayleigh) ---
    q_pure_rayleigh = q_model(h_cutoff=1e9)
    h_c = fit_h_cutoff(q_obs)

    # --- extremum analysis across the visible band ---------------------------
    extrema = []
    for lam in (450.0, 550.0, 650.0):
        h_star, tau0 = extremum_altitude(lam)
        extrema.append({
            "wavelength_nm": lam,
            "tau0_sea_level": round(tau0, 4),
            "h_star_m": round(h_star, 1),
            "interior_max_physical": h_star > 0.0,
        })
    # what optical depth would place the maximum at, e.g., 4000 m?
    tau_for_4km = math.exp(4000.0 / H_SCALE)

    # --- corrected predictions vs measured chromaticity ----------------------
    rows = []
    worst = 0.0
    for entry in obs["altitudes"]:
        h = float(entry["altitude_m"])
        x_m, y_m = entry["xy_measured"]
        spec = lambda lam, hh=h: radiance_with_hc(hh, lam, h_c)
        x_p, y_p = chromaticity(spec)
        d = math.hypot(x_p - x_m, y_p - y_m)
        worst = max(worst, d)
        rows.append({
            "altitude_m": int(h),
            "xy_measured": [x_m, y_m],
            "xy_predicted": [round(x_p, 6), round(y_p, 6)],
            "delta_xy": round(d, 6),
            "pass": d < XY_THRESHOLD,
        })

    result = {
        "Q_obs": q_obs,
        "Q_pure_rayleigh_no_correction": round(q_pure_rayleigh, 6),
        "fitted_h_cutoff_m": round(h_c, 1),
        "fitted_slope_per_m": round(1.0 / h_c, 8),
        "xy_threshold": XY_THRESHOLD,
        "worst_delta_xy": round(worst, 6),
        "all_pass": worst < XY_THRESHOLD,
        "extremum_analysis": extrema,
        "tau0_required_for_hstar_4000m": round(tau_for_4km, 4),
        "residuals": rows,
    }
    with open(os.path.join(HERE, "fit.json"), "w") as f:
        json.dump(result, f, indent=2)
        f.write("\n")

    print(f"Q observed (4000/0)                = {q_obs:.5f}")
    print(f"Q pure-Rayleigh, no altitude fix   = {q_pure_rayleigh:.5f} "
          f"(bias {q_pure_rayleigh - q_obs:+.5f})")
    print(f"fitted linear cutoff h_c           = {h_c:.1f} m "
          f"(slope alpha = {1/h_c:.3e} /m)")
    print("\nextremum h* = H ln(tau0):")
    for e in extrema:
        tag = "physical interior max" if e["interior_max_physical"] \
            else "h*<0 -> monotone darkening above sea level"
        print(f"  {e['wavelength_nm']:.0f} nm: "
              f"tau0={e['tau0_sea_level']:.4f}, h*={e['h_star_m']:.0f} m  ({tag})")
    print(f"tau0 needed for h* = 4000 m       = {tau_for_4km:.3f}")
    print(f"\n{'h[m]':>5} {'x_meas':>9} {'y_meas':>9} "
          f"{'x_pred':>9} {'y_pred':>9} {'d_xy':>8} pass")
    for r in rows:
        xm, ym = r["xy_measured"]
        xp, yp = r["xy_predicted"]
        print(f"{r['altitude_m']:>5} {xm:>9.5f} {ym:>9.5f} "
              f"{xp:>9.5f} {yp:>9.5f} {r['delta_xy']:>8.5f} {int(r['pass'])}")
    print(f"\nworst |delta xy| = {worst:.5f}, threshold {XY_THRESHOLD}, "
          f"all_pass = {worst < XY_THRESHOLD}")


if __name__ == "__main__":
    main()
