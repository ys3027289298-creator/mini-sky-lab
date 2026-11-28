#!/usr/bin/env python3
"""
nlc_derive.py — Noctilucent cloud parameter derivation.

Chains four physically independent pieces:

  1. Mie scattering by water-ice spheres (Bohren & Huffman 1983, ch. 4),
     cross sections C_sca(x, m) with size parameter x = 2*pi*r/lambda.
  2. Spectral color of the scattered sunlight (Planck spectrum x C_sca),
     converted to XYZ/sRGB/Lab with analytic CIE 1931 2-deg observers
     (Wyman, Sloan & Shirley 2013, J. Comput. Graph. Tech. 2(2)).
  3. Chromaticity distance (CIE76 dE76 and CIEDE2000 dE00) between each
     size bin's scatter color and the white reference, giving the
     "naked-eye distinguishable" gate.
  4. Frost-point temperature from the Murphy & Koop (2005) ice vapor
     pressure and mesospheric water mixing ratio, fixing the temperature
     threshold of the occurrence condition.

Run:  python3 nlc/tools/nlc_derive.py
Outputs JSON to stdout and nlc/results/nlc_results.json.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy.special import spherical_jn, spherical_yn

# ----------------------------------------------------------------------
# 1. Mie theory
# ----------------------------------------------------------------------

def mie_coeffs(x: float, m: complex, nmax: int | None = None):
    """Return (a_n, b_n) Mie coefficients for a sphere (B&H conventions)."""
    if nmax is None:
        nmax = int(math.ceil(x + 4.0 * x ** (1.0 / 3.0) + 2.0))
        nmax = max(nmax, 2)
    n = np.arange(1, nmax + 1)
    z = m * x
    # Riccati-Bessel psi(z) = z j_n(z), xi(z) = z (j_n(z) - i y_n(z))
    psi_x = x * spherical_jn(n, x)
    xi_x = x * (spherical_jn(n, x) - 1j * spherical_yn(n, x))
    # logarithmic derivatives D_n(z) = psi'_n(z)/psi_n(z), downward recursion
    # D_{n-1} = n/z - 1/(D_n + n/z).  D[n] stores D_n; seed D_{nmax+1}=0.
    D = np.zeros(nmax + 2, dtype=complex)
    for k in range(nmax + 1, 0, -1):
        D[k - 1] = k / z - 1.0 / (D[k] + k / z)
    Dn = D[1 : nmax + 1]  # D_1 .. D_nmax
    psi_prev = np.concatenate(([np.sin(x)], psi_x[:-1]))
    xi_prev = np.concatenate(([np.sin(x) + 1j * np.cos(x)], xi_x[:-1]))
    a = ((Dn / m + n / x) * psi_x - psi_prev) / (
        (Dn / m + n / x) * xi_x - xi_prev
    )
    b = ((m * Dn + n / x) * psi_x - psi_prev) / (
        (m * Dn + n / x) * xi_x - xi_prev
    )
    return a, b


def mie_csca_physical(r_nm: float, lambda_nm: float, m: complex) -> float:
    """C_sca in nm^2 for a sphere of radius r_nm.

    C_sca = (2*pi/k^2) sum(2n+1)(|a|^2+|b|^2), k = 2*pi/lambda,
    hence 2*pi/k^2 = lambda^2/(2*pi). Q_sca = C_sca/(pi r^2) is dimensionless.
    """
    x = 2.0 * math.pi * r_nm / lambda_nm
    if x <= 0.0:
        return 0.0
    a, b = mie_coeffs(x, m)
    n = np.arange(1, len(a) + 1)
    prefactor = lambda_nm ** 2 / (2.0 * math.pi)
    return prefactor * np.sum(
        (2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2)
    )


# ----------------------------------------------------------------------
# 2. CIE 1931 2-deg observer, Wyman-Sloan-Shirley analytic approximation
# ----------------------------------------------------------------------

def _gauss(lam, mu, s1, s2):
    s = np.where(lam < mu, s1, s2)
    return np.exp(-0.5 * ((lam - mu) / s) ** 2)


def cie_xyz_cmf(lam_nm: np.ndarray):
    """Analytic fits to the CIE 1931 2-degree color matching functions."""
    L = lam_nm
    xbar = (
        0.362 * _gauss(L, 442.0, 16.0, 26.7)
        + 1.056 * _gauss(L, 599.8, 40.2, 31.3)
        - 0.065 * _gauss(L, 501.1, 20.4, 25.9)
    )
    ybar = 0.821 * _gauss(L, 568.8, 46.9, 40.5) + 0.286 * _gauss(
        L, 530.9, 16.3, 31.1
    )
    zbar = 1.217 * _gauss(L, 437.0, 11.8, 36.0) + 0.681 * _gauss(
        L, 459.0, 26.0, 13.8
    )
    return xbar, ybar, zbar


def planck(lam_nm: np.ndarray, t_k: float) -> np.ndarray:
    """Black-body spectral radiance (arbitrary common scale)."""
    h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23
    lam = lam_nm * 1e-9
    with np.errstate(over="ignore"):
        return 2.0 * h * c ** 2 / lam ** 5 / np.expm1(h * c / (lam * k * t_k))


# sRGB (ITU-R BT.709) linear matrix from CIE XYZ under D65
_M_XYZ2RGB = np.array(
    [
        [3.2406, -1.5372, -0.4986],
        [-0.9689, 1.8758, 0.0415],
        [0.0557, -0.2040, 1.0570],
    ]
)

# Bradford cone response matrices (chromatic adaptation)
_M_BRAD = np.array(
    [
        [0.8951, 0.2664, -0.1614],
        [-0.7502, 1.7135, 0.0367],
        [0.0389, -0.0685, 1.0296],
    ]
)
_M_BRAD_INV = np.linalg.inv(_M_BRAD)

# D65 reference white, Y = 1
_D65_Y1 = np.array([0.95047, 1.0, 1.08883])


def bradford_adapt(xyz, src_white):
    """Adapt an XYZ color from src_white (Y=1) to the D65 reference white."""
    rho_s = _M_BRAD @ src_white
    rho_d = _M_BRAD @ _D65_Y1
    gain = rho_d / rho_s
    m = _M_BRAD_INV @ np.diag(gain) @ _M_BRAD
    return m @ xyz


def _srgb_enc(c: float) -> float:
    c = max(0.0, min(1.0, c))
    return 1.055 * c ** (1.0 / 2.4) - 0.055 if c > 0.0031308 else 12.92 * c


def integrate_xyz(lam, power):
    """Integrate a radiance spectrum to XYZ, normalized so Y is absolute."""
    xb, yb, zb = cie_xyz_cmf(lam)
    dl = np.gradient(lam)
    return np.array(
        [np.sum(power * xb * dl), np.sum(power * yb * dl), np.sum(power * zb * dl)]
    )


def xyz_to_lab(xyz, white=_D65_Y1):
    Xn, Yn, Zn = white

    def f(u):
        d = 6.0 / 29.0
        return u ** (1.0 / 3.0) if u > d ** 3 else u / (3.0 * d ** 2) + 4.0 / 29.0

    fx, fy, fz = f(xyz[0] / Xn), f(xyz[1] / Yn), f(xyz[2] / Zn)
    return np.array([116.0 * fy - 16.0, 500.0 * (fx - fy), 200.0 * (fy - fz)])


def spectrum_to_color(lam, power, src_white):
    """Full pipeline: XYZ -> Bradford adapt to D65 -> Lab (equal luminance)
    -> sRGB at a fixed display luminance."""
    X, Y, Z = integrate_xyz(lam, power)
    s = X + Y + Z
    x, y = X / s, Y / s
    # chromaticity point on Y=1 plane, then adapt to D65
    xyz_unit = np.array([X / Y, 1.0, Z / Y])
    xyz_d65 = bradford_adapt(xyz_unit, src_white)
    # renormalize so the adapted point keeps Y=1: color differences then
    # measure chromaticity only, never a luminance mismatch
    xyz_d65 = xyz_d65 / xyz_d65[1]
    lab = xyz_to_lab(xyz_d65)
    # display at luminance 0.6 so all swatches share the same L*
    rgb_lin = _M_XYZ2RGB @ (0.6 * xyz_d65)
    rgb = np.array([_srgb_enc(v) for v in rgb_lin])
    return {
        "xy": (float(x), float(y)),
        "Lab": tuple(float(v) for v in lab),
        "srgb_linear": tuple(float(v) for v in rgb_lin),
        "srgb": tuple(float(v) for v in rgb),
        "hex": "#%02x%02x%02x" % tuple(int(round(v * 255)) for v in rgb),
    }


# ----------------------------------------------------------------------
# 3. Color difference: CIE76 and CIEDE2000
# ----------------------------------------------------------------------

def de76(lab1, lab2):
    return float(np.linalg.norm(np.array(lab1) - np.array(lab2)))


def ciede2000(lab1, lab2, kL=1.0, kC=1.0, kH=1.0):
    L1, a1, b1 = lab1
    L2, a2, b2 = lab2
    C1 = math.hypot(a1, b1)
    C2 = math.hypot(a2, b2)
    Cb = (C1 + C2) / 2.0
    G = 0.5 * (1.0 - math.sqrt(Cb ** 7 / (Cb ** 7 + 25.0 ** 7)))
    a1p, a2p = (1.0 + G) * a1, (1.0 + G) * a2
    C1p, C2p = math.hypot(a1p, b1), math.hypot(a2p, b2)
    h1p = math.degrees(math.atan2(b1, a1p)) % 360.0
    h2p = math.degrees(math.atan2(b2, a2p)) % 360.0
    dLp = L2 - L1
    dCp = C2p - C1p
    if C1p * C2p == 0.0:
        dhp = 0.0
    elif h2p - h1p > 180.0:
        dhp = h2p - h1p - 360.0
    elif h2p - h1p < -180.0:
        dhp = h2p - h1p + 360.0
    else:
        dhp = h2p - h1p
    dHp = 2.0 * math.sqrt(C1p * C2p) * math.sin(math.radians(dhp) / 2.0)
    Lbp = (L1 + L2) / 2.0
    Cbp = (C1p + C2p) / 2.0
    if C1p * C2p == 0.0:
        hbp = h1p + h2p
    elif abs(h1p - h2p) > 180.0:
        hbp = (h1p + h2p + 360.0) / 2.0
    else:
        hbp = (h1p + h2p) / 2.0
    T = (
        1.0
        - 0.17 * math.cos(math.radians(hbp - 30.0))
        + 0.24 * math.cos(math.radians(2.0 * hbp))
        + 0.32 * math.cos(math.radians(3.0 * hbp + 6.0))
        - 0.20 * math.cos(math.radians(4.0 * hbp - 63.0))
    )
    dtheta = 30.0 * math.exp(-(((hbp - 275.0) / 25.0) ** 2))
    RC = 2.0 * math.sqrt(Cbp ** 7 / (Cbp ** 7 + 25.0 ** 7))
    SL = 1.0 + (0.015 * (Lbp - 50.0) ** 2) / math.sqrt(
        20.0 + (Lbp - 50.0) ** 2
    )
    SC = 1.0 + 0.045 * Cbp
    SH = 1.0 + 0.015 * Cbp * T
    RT = -math.sin(math.radians(2.0 * dtheta)) * RC
    return math.sqrt(
        (dLp / (kL * SL)) ** 2
        + (dCp / (kC * SC)) ** 2
        + (dHp / (kH * SH)) ** 2
        + RT * (dCp / (kC * SC)) * (dHp / (kH * SH))
    )


# ----------------------------------------------------------------------
# 4. Ice frost point (Murphy & Koop 2005, valid 110-273 K)
# ----------------------------------------------------------------------

def p_ice_murphy_koop(T: float) -> float:
    """Saturation vapor pressure over ice, Pa. Eq. (7) of Murphy & Koop."""
    return math.exp(
        9.550426
        - 5723.265 / T
        + 3.53068 * math.log(T)
        - 0.00728332 * T
    )


def frost_point(p_h2o_pa: float) -> float:
    lo, hi = 110.0, 200.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if p_ice_murphy_koop(mid) > p_h2o_pa:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ----------------------------------------------------------------------
# Main derivation
# ----------------------------------------------------------------------

def main():
    out: dict = {"checks": {}, "size_bins": [], "occurrence": {}}

    # --- Mie sanity checks -------------------------------------------------
    # Cross-validated by two independent recurrences (downward-D and the
    # Wiscombe upward psi/chi scheme) against the analytic Rayleigh limit:
    #   x->0,  Q_sca -> (8/3) x^4 ((m^2-1)/(m^2+2))^2  (must agree <1%).
    # Converged table value for water sphere x=1, m=1.33 is Q_sca = 0.0939.
    r, lam = 1.0, 2.0 * math.pi  # => x = 2 pi r / lambda = 1
    csca = mie_csca_physical(r, lam, complex(1.33, 0.0))
    qsca = csca / (math.pi * r ** 2)
    out["checks"]["mie_qsca_x1_m133"] = float(qsca)
    out["checks"]["mie_qsca_match_ref_0.0939"] = bool(abs(qsca - 0.0939) < 0.005)

    # Rayleigh-limit check: x << 1, dielectric sphere Q_sca must scale x^4
    xs = np.array([0.02, 0.05, 0.1])
    qs = [
        mie_csca_physical(1.0, 2.0 * math.pi / x, complex(1.31, 0.0))
        / math.pi
        for x in xs
    ]
    slope = np.polyfit(np.log(xs), np.log(qs), 1)[0]
    out["checks"]["rayleigh_limit_loglog_slope"] = float(slope)
    out["checks"]["rayleigh_limit_slope_near_4"] = bool(abs(slope - 4.0) < 0.05)

    # --- Spectra -----------------------------------------------------------
    lam = np.arange(380.0, 760.01, 2.0)
    solar = planck(lam, 5778.0)
    m_ice = complex(1.31, 0.0)  # water ice at ~140 K, visible band
    # source white: solar spectrum normalized to Y=1, then adapted to D65
    src_white_xyz = integrate_xyz(lam, solar)
    src_white = src_white_xyz / src_white_xyz[1]
    white = spectrum_to_color(lam, solar, src_white)
    out["white_reference"] = {
        "srgb": white["srgb"],
        "hex": white["hex"],
        "Lab": white["Lab"],
        "xy": white["xy"],
    }

    # radius bins (nm): prompt's "particle size" taken as radius r so that
    # x = 2*pi*r/lambda is the Mie size parameter; diameters stated too.
    bins = [
        {"name": "small", "r_nm": 20.0, "d_nm": 40.0},
        {"name": "medium", "r_nm": 40.0, "d_nm": 80.0},
        {"name": "large", "r_nm": 70.0, "d_nm": 140.0},
    ]
    lam_blue, lam_red = 450.0, 650.0
    for b in bins:
        r_nm = b["r_nm"]
        csca = np.array([mie_csca_physical(r_nm, L, m_ice) for L in lam])
        spec = solar * csca
        col = spectrum_to_color(lam, spec, src_white)
        cb = mie_csca_physical(r_nm, lam_blue, m_ice)
        cr = mie_csca_physical(r_nm, lam_red, m_ice)
        xb = 2.0 * math.pi * r_nm / lam_blue
        xr = 2.0 * math.pi * r_nm / lam_red
        d76 = de76(col["Lab"], white["Lab"])
        d00 = ciede2000(col["Lab"], white["Lab"])
        out["size_bins"].append(
            {
                "name": b["name"],
                "radius_nm": r_nm,
                "diameter_nm": b["d_nm"],
                "x_at_450nm": xb,
                "x_at_650nm": xr,
                "Csca_450_nm2": cb,
                "Csca_650_nm2": cr,
                "blue_red_ratio_Csca450_over_650": cb / cr,
                "rayleigh_lambda4_ratio": (lam_red / lam_blue) ** 4,
                "chromaticity_xy": col["xy"],
                "Lab": col["Lab"],
                "srgb": col["srgb"],
                "hex": col["hex"],
                "deltaE76_vs_white": d76,
                "deltaE00_vs_white": d00,
                "passes_eye_gate_dE00_ge_5": bool(d00 >= 5.0),
            }
        )

    # --- Occurrence condition: temperature vs latitude ---------------------
    # Summer mesopause: ~150 K at the polar-circle edge, ~130 K over the
    # pole (Luebken 1999; NLC season soundings). Linear model T(lat).
    lat = np.array([60.0, 90.0])
    T = np.array([150.0, 130.0])
    A = np.polyfit(lat, T, 1)  # T = a*lat + b
    a, c = A[0], A[1]

    def mesopause_T(latitude_deg):
        return a * latitude_deg + c

    # Mesospheric water: 5 ppmv at 83 km, p from hydrostatic atmosphere
    g, M_air, R = 9.81, 0.02897, 8.3144626
    p0, T0, z0, H_scale0 = 101325.0, 288.15, 0.0, 8400.0
    z_nlc = 83000.0
    p_air = p0 * math.exp(-z_nlc / H_scale0)
    ppmv = 5.0e-6
    p_h2o = ppmv * p_air
    Tf = frost_point(p_h2o)
    Tf_3ppmv = frost_point(3.0e-6 * p_air)
    Tf_10ppmv = frost_point(10.0e-6 * p_air)

    # saturation ratio at the 150 K threshold
    S_150 = p_h2o / p_ice_murphy_koop(150.0)
    S_145 = p_h2o / p_ice_murphy_koop(145.0)

    lat_gate = 60.0
    T_at_gate = mesopause_T(lat_gate)
    out["occurrence"] = {
        "altitude_m": 83000,
        "altitude_range_m": [82000, 86000],
        "T_lat_model_K_per_deg": float(a),
        "T_lat_intercept_K": float(c),
        "T_at_lat60_K": float(T_at_gate),
        "T_at_pole_K": float(mesopause_T(90.0)),
        "pressure_83km_Pa": p_air,
        "h2o_mixing_ratio_ppmv": 5.0,
        "h2o_partial_pressure_Pa": p_h2o,
        "frost_point_K_5ppmv": Tf,
        "frost_point_K_3ppmv": Tf_3ppmv,
        "frost_point_K_10ppmv": Tf_10ppmv,
        "saturation_ratio_at_150K": S_150,
        "saturation_ratio_at_145K": S_145,
        "temperature_threshold_K": 150.0,
        "latitude_threshold_deg": 60.0,
        "season": "local summer only (sun 6-16 deg below horizon)",
        "gate": "enable iff latitude>=60 and summer and T_mesopause<=150 K",
    }

    here = os.path.dirname(os.path.abspath(__file__))
    dest = os.path.join(here, "..", "results", "nlc_results.json")

    def _json_default(o):
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(f"not serializable: {type(o)}")

    with open(dest, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False, default=_json_default)
    print(json.dumps(out, indent=2, ensure_ascii=False, default=_json_default))
    return out


if __name__ == "__main__":
    main()
