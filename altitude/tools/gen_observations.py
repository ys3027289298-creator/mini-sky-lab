#!/usr/bin/env python3
"""Generate the "measured" zenith-sky observations used by the altitude module.

The generator plays the role of the field instrument + reference atmosphere:
it emits CIE 1931 xy chromaticity and a blue/red radiance ratio at three
altitudes (0 / 2000 / 4000 m), plus the one calibration observable
Q_obs = (B/R at 4000 m) / (B/R at 0 m).

Physical model (single scattering, sun and view both at zenith; the geometric
phase factors cancel in chromaticity, so they are omitted):

  * exponential atmosphere, density n(h) = n0 * exp(-h/H)
  * Rayleigh optical depth of the column above h:
        tau_R(h, lam) = tau_R0 * (lam0/lam)^4 * exp(-h/H)
  * aerosol ("haze") correction, linear in altitude and clamped at h_c:
        tau_A(h, lam) = tau_A0 * (lam0/lam)   * max(1 - h/h_c, 0)
    the weak 1/lam wavelength dependence is what whitens the low sky
  * spectral zenith radiance:
        L(h, lam) = S(lam) * tau_R(h, lam)
                    * exp(-[tau_R(h, lam) + tau_A(h, lam)])
    i.e. in-scatter along the shortened column times two-way transmission.

A fixed-seed multiplicative perturbation stands in for measurement error, so
the run is reproducible and the noisy xy values are what the C tests compare
against. Stdlib only; run with `python3 -I tools/gen_observations.py`.
"""

import json
import math
import os
import random
import sys

# -I (isolated mode) does not put the script directory on sys.path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cie1931 import CMF

# --- atmosphere / optics constants (the reference atmosphere) ---------------
H_SCALE = 8000.0          # Rayleigh scale height [m]
LAM0 = 550.0             # reference wavelength [nm]
TAU_R0 = 0.100           # sea-level zenith Rayleigh optical depth at 550 nm
TAU_A0 = 0.120           # sea-level aerosol optical depth at 550 nm
H_CUTOFF = 4000.0        # linear haze correction reaches zero here [m]
SUN_T = 5778.0           # solar blackbody temperature [K]
C2 = 1.438776877e-2      # hc/k in m*K -> used with lam in nm below
ALTS = (0.0, 2000.0, 4000.0)
NOISE_SEED = 20261128
NOISE_SIGMA = 0.012      # 1.2 % multiplicative per-band measurement noise


def solar_spectrum(lam_nm):
    """Blackbody spectral radiance (normalization constant dropped)."""
    lam_m = lam_nm * 1e-9
    x = C2 / (lam_m * SUN_T)
    # guard the overflow at the violet end
    if x > 600.0:
        return 0.0
    return 1.0 / (lam_m ** 5 * (math.exp(x) - 1.0))


def rayleigh_tau(h, lam):
    return TAU_R0 * (LAM0 / lam) ** 4 * math.exp(-h / H_SCALE)


def aerosol_tau(h, lam):
    lin = max(1.0 - h / H_CUTOFF, 0.0)
    return TAU_A0 * (LAM0 / lam) * lin


def radiance(h, lam, include_aerosol):
    tau_r = rayleigh_tau(h, lam)
    tau = tau_r + (aerosol_tau(h, lam) if include_aerosol else 0.0)
    return solar_spectrum(lam) * tau_r * math.exp(-tau)


def xyz_from_spectrum(spectrum):
    """Tristimulus integrals on the 10 nm grid (rectangle rule, dlam=10)."""
    x = y = z = 0.0
    for lam, xb, yb, zb in CMF:
        l = spectrum(lam)
        x += l * xb
        y += l * yb
        z += l * zb
    return x, y, z


def chromaticity(spectrum):
    x, y, z = xyz_from_spectrum(spectrum)
    s = x + y + z
    return x / s, y / s


def blue_red_ratio(h, include_aerosol, noisy=None):
    """Mean in-scatter over blue (420-470) / red (600-650) bands."""
    def band(lo, hi):
        vals = []
        for lam, *_ in CMF:
            if lo <= lam <= hi:
                l = radiance(h, lam, include_aerosol)
                if noisy is not None:
                    l *= noisy[lam]
                vals.append(l)
        return sum(vals) / len(vals)
    return band(420, 470) / band(600, 650)


def main():
    rng = random.Random(NOISE_SEED)
    noisy = {lam: math.exp(rng.gauss(0.0, NOISE_SIGMA)) for lam, *_ in CMF}

    rows = []
    br_clean = {}
    br_noisy = {}
    for h in ALTS:
        spec_clean = lambda lam, hh=h: radiance(hh, lam, True)
        spec_noisy = lambda lam, hh=h: radiance(hh, lam, True) * noisy[lam]
        x_c, y_c = chromaticity(spec_clean)
        x_n, y_n = chromaticity(spec_noisy)
        rows.append({
            "altitude_m": round(h),
            "xy_clean": [round(x_c, 6), round(y_c, 6)],
            "xy_measured": [round(x_n, 6), round(y_n, 6)],
        })
        br_clean[h] = blue_red_ratio(h, True)
        br_noisy[h] = blue_red_ratio(h, True, noisy)

    q_obs = br_noisy[4000.0] / br_noisy[0.0]
    out = {
        "model": {
            "H_scale_m": H_SCALE,
            "lambda0_nm": LAM0,
            "tau_R0_at_550": TAU_R0,
            "h_cutoff_m": H_CUTOFF,
            "solar_blackbody_K": SUN_T,
            "noise_sigma": NOISE_SIGMA,
            "noise_seed": NOISE_SEED,
        },
        "altitudes": rows,
        "blue_red_ratio_measured": {
            str(int(h)): round(v, 6) for h, v in br_noisy.items()
        },
        "Q_obs_4000_over_0": round(q_obs, 6),
    }
    here = os.path.dirname(os.path.abspath(__file__))
    dst = os.path.join(here, "observations.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")

    # C-side mirror: keeps the self-contained C test on the same data without
    # parsing JSON. Regenerated together with observations.json.
    hdr = os.path.join(here, "..", "src", "observations.h")
    with open(hdr, "w") as f:
        f.write("/* Generated by tools/gen_observations.py -- do not edit. */\n")
        f.write("#ifndef OBSERVATIONS_H\n#define OBSERVATIONS_H\n")
        f.write(f"#define OBS_N_ALT {len(ALTS)}\n")
        f.write(f"#define OBS_Q_OBS {q_obs:.8f}\n")
        f.write(f"#define OBS_TAU_R0 {TAU_R0:.6f}\n")
        f.write(f"#define OBS_TAU_A0 {TAU_A0:.6f}\n")
        f.write(f"#define OBS_H_SCALE {H_SCALE:.1f}\n")
        f.write(f"#define OBS_LAM0 {LAM0:.1f}\n")
        f.write(f"#define OBS_H_CUTOFF_TRUE {H_CUTOFF:.1f}\n")
        f.write("static const double OBS_ALT[OBS_N_ALT] = {"
                + ", ".join(str(int(h)) for h in ALTS) + "};\n")
        f.write("static const double OBS_XY_MEAS[OBS_N_ALT][2] = {\n")
        for e in rows:
            f.write(f"    {{{e['xy_measured'][0]:.8f}, {e['xy_measured'][1]:.8f}}},\n")
        f.write("};\n")
        f.write("static const double OBS_XY_CLEAN[OBS_N_ALT][2] = {\n")
        for e in rows:
            f.write(f"    {{{e['xy_clean'][0]:.8f}, {e['xy_clean'][1]:.8f}}},\n")
        f.write("};\n#endif\n")

    # human-readable echo
    print(f"{'h[m]':>5} {'x_clean':>9} {'y_clean':>9} "
          f"{'x_meas':>9} {'y_meas':>9} {'B/R':>8}")
    for row, h in zip(rows, ALTS):
        xc, yc = row["xy_clean"]
        xm, ym = row["xy_measured"]
        print(f"{int(h):>5} {xc:>9.5f} {yc:>9.5f} "
              f"{xm:>9.5f} {ym:>9.5f} {br_noisy[h]:>8.4f}")
    print(f"Q_obs = B/R(4000)/B/R(0) = {q_obs:.5f}")
    print("wrote", dst)


if __name__ == "__main__":
    main()
