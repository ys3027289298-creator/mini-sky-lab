#!/usr/bin/env python3
"""Derive the eclipse curve constants from reference data. Pure stdlib.

1. tau_adapt: cone phase of the Pugh (1975) dark-adaptation series,
   digitised in the R package `Dark` (data object `dark`).  A reference
   sample of the threshold-vs-time points is embedded below; the model
   is the cone exponential  y = CT + CC * exp(-t / tau).
   The package's seven-parameter fit to the full series gives
   tau = 1.609 min; the early-window fit here is the cross-check.

2. tau_drop: last decade of photospheric light at second contact.
   Near internal tangency the uncovered solar area is a lune,
       A(g) = c_A * g^(3/2),  c_A = (4/(3*pi)) * sqrt(2k/(k-1)),
   with k the Moon/Sun radius ratio and g the limb clearance in solar
   radii.  The photosphere reaches the coronal level Lc when
   g1 = (Lc/c_A)^(2/3); one decade above that at g10 = g1 * 10^(2/3).
   The sweep time is (g10-g1)*rho/v, and the exponential-equivalent
   constant is that time divided by ln(10).

Run: python3 eclipse/tools/derive.py
"""
import math

# Pugh (1975), Fig. 1; values digitised by the `Dark` R package (v0.9.9).
# t in minutes, threshold in log10 luminance (arbitrary zero).
POINTS = [
    (0.001, -0.2488), (0.052, -0.7428), (0.150, -0.8500), (0.252, -0.9795),
    (0.404, -1.1479), (0.679, -0.8168), (0.942, -1.2683), (1.211, -1.5488),
    (1.409, -1.4917), (1.648, -1.3367), (1.929, -1.6376), (2.371, -1.7171),
    (2.597, -1.7523), (3.204, -1.7390), (3.631, -1.8406), (4.337, -1.7889),
    (5.050, -1.9244), (5.641, -1.8259), (6.458, -1.9187), (6.710, -1.9907),
    (7.528, -2.0032), (8.158, -2.0306), (8.649, -2.0065),
]

def cone_fit(points, t_lo=0.0, t_hi=8.7):
    """Variable projection: for each tau the two linear coefficients are exact."""
    pts = [(t, y) for t, y in points if t_lo <= t <= t_hi]
    best = None
    for i in range(1, 400001):
        tau = 0.2 + 4.8 * i / 400000.0
        e = [math.exp(-t / tau) for t, _ in pts]
        n = len(pts)
        se = sum(e); see = sum(v * v for v in e)
        sy = sum(y for _, y in pts); sey = sum(v * y for v, (_, y) in zip(e, pts))
        det = n * see - se * se
        if abs(det) < 1e-15:
            continue
        cc = (n * sey - se * sy) / det
        ct = (sy - cc * se) / n
        rss = sum((ct + cc * v - y) ** 2 for v, (_, y) in zip(e, pts))
        if best is None or rss < best[0]:
            best = (rss, tau, ct, cc)
    rss, tau, ct, cc = best
    rms = math.sqrt(rss / len(pts))
    return tau, ct, cc, rms

def lune_fraction(k, g):
    """Exact uncovered fraction of the solar disk (double precision)."""
    d = k - 1.0 + g
    if d >= k + 1.0:
        return 1.0
    if d <= abs(k - 1.0):
        return 0.0 if k > 1.0 else 1.0
    a1 = math.acos((d * d + 1.0 - k * k) / (2 * d))
    a2 = math.acos((d * d + k * k - 1.0) / (2 * d * k))
    lens = a1 + k * k * a2 - 0.5 * math.sqrt(
        (-d + k + 1.0) * (d + k - 1.0) * (d - k + 1.0) * (d + k + 1.0))
    return (math.pi - lens) / math.pi

def drop_constants(k, v, rho=960.0, lc=1e-6):
    c_a = (4.0 / (3.0 * math.pi)) * math.sqrt(2.0 * k / (k - 1.0))
    g1 = (lc / c_a) ** (2.0 / 3.0)
    g10 = (10.0 * lc / c_a) ** (2.0 / 3.0)
    dt = (g10 - g1) * rho / v
    return c_a, g1, g10, dt, dt / math.log(10.0)

def curve(t, tau_d, tau_a, delta, total):
    fast = delta * (1.0 - math.exp(-t / tau_d))
    slow = (total - delta) * (1.0 - math.exp(-t / tau_a))
    return 10.0 ** (-(fast + slow))

if __name__ == "__main__":
    tau, ct, cc, rms = cone_fit(POINTS)
    print("== adaptation ==")
    print(f"early-window cone fit (t<=8.7 min): tau={tau:.3f} min "
          f"({tau*60:.1f} s) CT={ct:.3f} CC={cc:.3f} rms={rms:.3f} dex")
    tau_ref = 1.6091447
    print(f"reference P7c fit, full series     : tau={tau_ref:.3f} min "
          f"({tau_ref*60:.1f} s)")
    print(f"ERG literature (Paupoo 2000, Wood 2011): 1.5-1.95 min")
    print()

    print("== drop ==")
    rho, v = 960.0, 0.5
    k_adopted = 1.0 + v * 120.0 / (2.0 * rho)   # ~120 s totality
    for k in (1.02, 1.03, k_adopted, 1.05, 1.08):
        c_a, g1, g10, dt, td = drop_constants(k, v, rho)
        print(f"k={k:.3f} c_A={c_a:.4f} g1={g1*rho:.4f}\" g10={g10*rho:.4f}\" "
              f"dt={dt:.3f}s tau_drop={td:.4f}s")
    c_a, g1, g10, dt, td = drop_constants(k_adopted, v, rho)
    print(f"adopted k={k_adopted:.5f}: tau_drop={td:.4f} s, "
          f"totality={2*rho*(k_adopted-1)/v:.0f} s")
    print()
    print("== sensitivity, k linked to a 120 s totality ==")
    for vv in (0.45, 0.50, 0.55):
        kk = 1.0 + vv * 120.0 / (2 * rho)
        _, _, _, _, t = drop_constants(kk, vv, rho)
        print(f"v={vv:.2f}\"/s k={kk:.4f} tau_drop={t:.4f}s")
    print()

    print("== adopted curve ==")
    tau_a = tau_ref * 60.0
    delta, total = 1.0, 6.0
    print(f"tau_drop={td:.4f}s tau_adapt={tau_a:.2f}s ratio={tau_a/td:.0f} "
          f"-> {'double' if tau_a/td >= 100 else 'single'}")
    print(f"delta={delta:.2f} total={total:.2f} adapt={total-delta:.2f} decades")
    for t in (0.0, 0.13, 0.39, 1.0, 10.0, 41.3, 96.55, 300.0, 600.0, 1e6):
        print(f"  t={t:9.2f}s  V={10**math.log10(curve(t, td, tau_a, delta, total)):.4e}  "
              f"dim={-math.log10(curve(t, td, tau_a, delta, total)):.3f} dex")
    print("half-dimming time:", tau_a * math.log((total - delta) / (total / 2 - delta)))
    print("95% time:", tau_a * math.log(20.0))
    print()
    print("== lune approximation check ==")
    c_a, _, _, _, _ = drop_constants(k_adopted, v)
    for g in (1e-2, 1e-3, 1e-4):
        print(f"k={k_adopted:.5f} g={g:.0e}: asym={c_a*g**1.5:.6e} "
              f"exact={lune_fraction(k_adopted,g):.6e} "
              f"err={(c_a*g**1.5)/lune_fraction(k_adopted,g)-1:+.3%}")
