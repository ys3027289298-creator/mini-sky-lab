#!/usr/bin/env python3
"""HDR sky tone-mapping switch analysis (closed-form, no Monte Carlo).

Display white normalized to W = 1. Two candidate display mappings:

  hard clip H(x) = min(x, 1)
  soft knee S(x) = x                                        x <= x0
                 = x0 + k (1 - exp(-(x - x0) / k))          x >  x0

C0 alignment at the switch: S(x0) = x0 = H(x0) and S'(x0+) = 1 = H'(x0-),
so the two mappings meet with equal value AND equal slope (numerical slope
gap ~1e-6). The asymptote x0 + k is free, bounded only by displayable
headroom x0 + k <= A_MAX (1.25 W): pinning it to white while also matching
slope forces S <= H in energy everywhere, so the normalized losses could
never cross.

Losses, different in kind, each normalized by scene mean mu:
  hard  Lh_n = E[(X-1)+] / mu          over-range energy thrown away
  soft  Ls_n = E[X - S(X)] / mu        mean-brightness shift of the frame
Policy flips where Lh_n = Ls_n; the knee there is the switch point x0*.

Two-sided mean output gap if the policy flips on a day-to-day drifting scene:
  Delta(p) = E[H(X) - S(X)]; safety requirement |Delta(p)| <= tau,
tau = 0.02 W (one Weber JND). The JND-safe band is the over-range-ratio range
around the switch within which a policy flip stays imperceptible.

The sky is a two-lognormal mixture (dome body + Mie/air-mass highlight tail).
Probabilities and first partial moments are closed-form via erf; the
e^{-(X-x0)/k} expectations use a composite midpoint rule on z = ln x, where
the lognormal density reduces to phi((z-m)/s)/s (verified against an
8,000,000-sample Monte Carlo in mc_check.py).
"""
import math

TAU = 0.02
A_MAX = 1.25            # soft-knee asymptote cap: at most 25% headroom over white
SQRT2 = math.sqrt(2.0)
SQRT2PI = math.sqrt(2.0 * math.pi)


# ------------------------------------------------------------- lognormal helpers
def ln_cdf(x, m, s):
    if x <= 0.0:
        return 0.0
    return 0.5 * (1.0 + math.erf((math.log(x) - m) / (s * SQRT2)))


def ln_moment1(a, b, m, s):
    """E[X * 1{a < X <= b}] for Lognormal with log-mean m, log-sigma s."""
    if b <= a:
        return 0.0
    em = math.exp(m + 0.5 * s * s)
    upper = 1.0 if math.isinf(b) else ln_cdf(b, m + s * s, s)
    lower = 0.0 if a <= 0.0 else ln_cdf(a, m + s * s, s)
    return em * (upper - lower)


def _z_midpoint(integrand_z, lo_x, hi_x, m, s, n=3000):
    """Composite midpoint rule on z = ln x.

    With u = (z-m)/s the standard lognormal density becomes
    f_X(x) dx = phi(u)/s dz (the x from dx = x dz cancels the 1/x), i.e.
    integrand_z receives z and is integrated against dz directly. Verified
    to reproduce both erf probabilities and 8M-sample Monte Carlo.
    """
    lo, hi = math.log(lo_x), math.log(hi_x)
    dz = (hi - lo) / n
    total = 0.0
    for i in range(n):
        total += integrand_z(lo + (i + 0.5) * dz)
    return total * dz


def _phi_standard(z, m, s):
    u = (z - m) / s
    return math.exp(-0.5 * u * u) / (s * SQRT2PI)


def ln_shifted_exp_int(lo_x, hi_x, k, m, s, x0):
    """E[e^{-(X-x0)/k} * 1{lo_x < X <= hi_x}] under Lognormal(m, s).

    On z = ln x: f_X(x) dx = phi((z-m)/s)/s dz.
    """
    if k <= 0 or hi_x <= lo_x:
        return 0.0
    hi_eff = hi_x if math.isfinite(hi_x) else math.exp(m + 7.0 * s)

    def integrand(z):
        x = math.exp(z)
        if x <= lo_x or x > hi_eff:
            return 0.0
        return math.exp(x0 / k - x / k) * _phi_standard(z, m, s)

    return _z_midpoint(integrand, lo_x, hi_eff, m, s)


def ln_exp_int(a, b, k, m, s):
    """E[e^{-X/k} * 1{a < X <= b}] under Lognormal(m, s)."""
    if b <= a or k <= 0:
        return 0.0
    hi_eff = b if math.isfinite(b) else math.exp(m + 7.0 * s)

    def integrand(z):
        x = math.exp(z)
        if x <= a or x > hi_eff:
            return 0.0
        return math.exp(-x / k) * _phi_standard(z, m, s)

    return _z_midpoint(integrand, a, hi_eff, m, s)


class Sky:
    """Two-lognormal mixture: sky-dome body + highlight tail.

    Tail level follows air-mass/transmittance physics in sun/ (Kasten-Young
    AM, exponential extinction); tail width follows the Mie forward lobe in
    scatter/; fog lifts and narrows the body.
    """

    def __init__(self, name, body, tail):
        self.name = name
        self.comps = [
            (body[0], math.log(body[1]), body[2]),
            (tail[0], math.log(tail[1]), tail[2]),
        ]

    def _weights(self):
        wsum = sum(w for w, _, _ in self.comps)
        return [(w / wsum, m, s) for w, m, s in self.comps]

    def mean(self):
        return sum(w * math.exp(m + 0.5 * s * s) for w, m, s in self._weights())

    def p_over(self):
        return sum(w * (1.0 - ln_cdf(1.0, m, s)) for w, m, s in self._weights())

    def with_tail_weight(self, tw):
        (wb, mb, sb), (_, mt, st) = self.comps
        return Sky(self.name, (wb, math.exp(mb), sb), (tw, math.exp(mt), st))


# ------------------------------------------------------------------- evaluations
def hard_loss(sky):
    v = 0.0
    for w, m, s in sky._weights():
        v += w * (ln_moment1(1.0, math.inf, m, s) - (1.0 - ln_cdf(1.0, m, s)))
    return v


def soft_shift_and_gap(sky, x0, k):
    """E[X-S(X)] and E[H(X)-S(X)], built from exact truncated moments.

    For X > x0 write S(X) = x0 + k(1 - e^{-(X-x0)/k}). Define
      E1(a,b) = E[e^{-(X-x0)/k} 1{a < X <= b}]   (shifted integral)
      M1(a,b) = E[X 1{a < X <= b}]                (first partial moment)
      Q(a,b)  = P(a < X <= b).
    Then per component:
      X-S on (x0,inf) = M1(x0,inf) - x0 Q(x0,inf) - k Q(x0,inf) + k E1(x0,inf)
      gap on (x0,1]   = M1(x0,1) - x0 Q(x0,1) - k Q(x0,1) + k E1(x0,1)
      gap on (1,inf)  = (1-x0) Q(1,inf) - k Q(1,inf) + k E1(1,inf)
    """
    ls = gap = 0.0
    for w, m, s in sky._weights():
        q_hi = 1.0 - ln_cdf(x0, m, s)
        m_hi = ln_moment1(x0, math.inf, m, s)
        e_hi = ln_shifted_exp_int(x0, math.inf, k, m, s, x0)
        ls += w * (m_hi - (x0 + k) * q_hi + k * e_hi)

        q_mid = ln_cdf(1.0, m, s) - ln_cdf(x0, m, s)
        m_mid = ln_moment1(x0, 1.0, m, s)
        e_mid = ln_shifted_exp_int(x0, 1.0, k, m, s, x0)
        q_top = 1.0 - ln_cdf(1.0, m, s)
        e_top = ln_shifted_exp_int(1.0, math.inf, k, m, s, x0)
        gap += w * (
            m_mid - (x0 + k) * q_mid + k * e_mid
            + (1.0 - x0 - k) * q_top + k * e_top
        )
    return ls, gap


def evaluate(sky, x0, k):
    mu = sky.mean()
    lh = hard_loss(sky)
    ls, gap = soft_shift_and_gap(sky, x0, k)
    return dict(p=sky.p_over(), Lh_n=lh / mu, Ls_n=ls / mu, Delta=gap,
                x0=x0, k=k, asymptote=x0 + k, mu=mu)


def solve_balance(sky, x0):
    """k so that Ls_n = Lh_n at fixed x0 (bisection), subject to the
    displayable-asymptote cap x0 + k <= A_MAX."""
    target = evaluate(sky, x0, 1e-6)["Lh_n"]
    k_cap = max(1e-4, A_MAX - x0)

    def f(k):
        return evaluate(sky, x0, k)["Ls_n"] - target

    lo, hi = 1e-4, k_cap
    if f(lo) * f(hi) > 0:
        return None
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return evaluate(sky, x0, 0.5 * (lo + hi))


def solve_scene(sky):
    balances = []
    for i in range(25):
        x0 = 0.50 + 0.48 * i / 24
        r = solve_balance(sky, x0)
        if r:
            balances.append(r)
    if not balances:
        return None, None
    safe = [r for r in balances if r["Delta"] <= TAU]
    op = safe[0] if safe else balances[-1]
    return balances, op


def safe_band(sky, op, n_scan=60):
    """With the operating knee (x0*, k*) held fixed, scan the tail weight and
    return (p_low, p_high) between which |Delta(p)| <= tau, plus the local
    slope dDelta/dp estimated across the balance point."""
    base_w = sky.comps[1][0]
    rows = []
    for i in range(n_scan + 1):
        f = 0.2 + 2.8 * i / n_scan                    # weight multiplier 0.2 .. 3.0
        r = evaluate(sky.with_tail_weight(base_w * f), op["x0"], op["k"])
        rows.append((f, r))
    inside = [r for _, r in rows if abs(r["Delta"]) <= TAU]
    p_low = inside[0]["p"] if inside else float("nan")
    p_high = inside[-1]["p"] if inside else float("nan")
    # local slope around the operating point (f = 1)
    near = sorted(rows, key=lambda fr: abs(fr[0] - 1.0))[:4]
    near.sort(key=lambda fr: fr[0])
    (f0, r0), (f1, r1) = near[0], near[-1]
    slope = (r1["Delta"] - r0["Delta"]) / (r1["p"] - r0["p"]) if r1["p"] > r0["p"] else float("nan")
    return p_low, p_high, slope, rows


def alignment_report(op):
    """Value and slope of H and S at the anchor x0* (the continuity evidence)."""
    x0, k = op["x0"], op["k"]
    eps = 1e-5

    def s(x):
        return x if x <= x0 else x0 + k * (1 - math.exp(-(x - x0) / k))

    s_slope = (s(x0 + eps) - s(x0 - eps)) / (2 * eps)
    return dict(value_gap=abs(s(x0) - min(x0, 1.0)),
                hard_slope=1.0, soft_slope=s_slope,
                slope_gap=abs(s_slope - 1.0))


SCENES = [
    Sky("sunny_noon  (high sun, AM~1.5, sharp Mie disk)",
        body=(0.97, 0.35, 0.45), tail=(0.030, 6.0, 0.35)),
    Sky("sunrise     (low sun, AM~12, broad red limb)",
        body=(0.88, 0.42, 0.55), tail=(0.120, 2.2, 0.60)),
    Sky("foggy_overcast (high AM, narrow lifted distribution)",
        body=(0.997, 0.60, 0.20), tail=(0.003, 1.4, 0.18)),
]

def main():
    print(f"JND budget tau = {TAU:.2f} W, soft-asymptote cap A_MAX = {A_MAX:.2f} W\n")
    results = []
    for sky in SCENES:
        balances, op = solve_scene(sky)
        p_low, p_high, slope, rows = safe_band(sky, op)
        align = alignment_report(op)
        results.append((sky, op, p_low, p_high, slope, rows, align))

        print("=" * 92)
        print(sky.name)
        print(f"  scene mean mu                       = {op['mu']:6.3f} W")
        print(f"  over-range ratio p (the switch var) = {op['p']*100:6.2f} %")
        print(f"  normalized losses at switch Lh=Ls   = {op['Lh_n']:6.4f}")
        print(f"  knee (curve alignment point) x0*   = {op['x0']:6.3f}   k* = {op['k']:6.3f}")
        print(f"  soft asymptote x0+k                 = {op['asymptote']:6.3f} W  "
              f"(<= {A_MAX})")
        print(f"  two-sided output gap at switch      = {op['Delta']:6.4f} W  "
              f"(tau = {TAU})")
        print(f"  anchor value gap |S(x0)-H(x0)|      = {align['value_gap']:6.1e}")
        print(f"  anchor slopes H'={align['hard_slope']:.4f}  "
              f"S'={align['soft_slope']:.4f}  gap={align['slope_gap']:.2e}")
        print(f"  JND-safe band |Delta|<=tau: p in    = [{p_low*100:5.2f}%, {p_high*100:5.2f}%]")
        print(f"  local sensitivity |dDelta/dp|       = {abs(slope):6.3f} W per unit p")

    print("\n" + "=" * 92)
    print("Delta(p) across the safe band, operating knee held fixed (day-to-day drift):")
    for sky, op, p_low, p_high, slope, rows, align in results:
        print(f" -- {sky.name[:46]} (x0*={op['x0']:.3f}, k*={op['k']:.3f})")
        for f, r in rows[::10]:
            mark = "safe " if abs(r["Delta"]) <= TAU else "JND  "
            print(f"   {mark} p={r['p']*100:6.2f}%  Delta={r['Delta']:+.4f}  "
                  f"Lh_n={r['Lh_n']:.4f} Ls_n={r['Ls_n']:.4f}  "
                  f"-> {'HARD clip' if r['Lh_n'] < r['Ls_n'] else 'SOFT compress'}")

    print("\n" + "=" * 92)
    print(f"{'scene':15s} {'p(%)':>6s} {'Lh=Ls':>7s} {'Delta':>8s} {'x0*':>6s} {'k*':>6s} "
          f"{'asymp':>6s} {'band lo%':>9s} {'band hi%':>9s}")
    for sky, op, p_low, p_high, slope, rows, align in results:
        print(f"{sky.name[:15]:15s} {op['p']*100:6.2f} {op['Lh_n']:7.4f} {op['Delta']:8.4f} "
              f"{op['x0']:6.3f} {op['k']:6.3f} {op['asymptote']:6.3f} "
              f"{p_low*100:9.2f} {p_high*100:9.2f}")


if __name__ == "__main__":
    main()
