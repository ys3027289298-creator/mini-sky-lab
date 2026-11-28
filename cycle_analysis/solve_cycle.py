"""Day/night cycle sizing from a session-length distribution.

Model
-----
T : cycle length (real minutes)
w : sunset visibility window (minutes), 0 < w < T
X : session length, CDF F, density f, support x >= 0
phi: entry phase, uniform on [0, T), independent of X

A session of length x covers a sunset iff its arc on the phase circle
intersects the sunset window arc. Miss probability for fixed x is
max(0, (T-w-x)/T). With s = T - w:

    P_cover(T) = 1 - q(s) / T,   q(s) = E[(s - X)_+] = integral_0^s (s-x) f(x) dx

Target coverage c (e.g. 0.8) gives q(s) = (1-c)(s + w), solved for s,
then T* = s + w: the LONGEST cycle still meeting the coverage target.

Repetition: median session m = F^-1(0.5); median player sees ~m/T sunsets.
Cap at rho_max  =>  T >= m / rho_max.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import lognorm, uniform

rng = np.random.default_rng(20261129)


def q_factory(f):
    """q(s) = E[(s-X)+] for a session with density f."""
    def q(s):
        if s <= 0:
            return 0.0
        return quad(lambda x: (s - x) * f(x), 0.0, s, epsabs=1e-12, epsrel=1e-12)[0]
    return q


def solve_T_star(f, w, c):
    """Longest cycle with coverage >= c."""
    q = q_factory(f)
    # q(s) - (1-c)(s+w) = 0 ; derivative F(s)-(1-c) crosses zero once => unique root
    rhs = lambda s: (1.0 - c) * (s + w)
    hi = 1.0
    while q(hi) <= rhs(hi):
        hi *= 2.0
    s_star = brentq(lambda s: q(s) - rhs(s), 0.0, hi, xtol=1e-10)
    return s_star + w, s_star, q


def coverage(f, T, w):
    if T <= w:
        return 1.0
    q = q_factory(f)
    return 1.0 - q(T - w) / T


def monte_carlo(dist, T, w, n=4_000_000):
    x = dist.rvs(size=n, random_state=rng)
    phi = rng.uniform(0.0, T, size=n)
    # covered unless the whole session fits in the complement arc of length T-w
    miss = (x < T - w) & (rng.uniform(0.0, 1.0, size=n) < (T - w - x) / T)
    return 1.0 - miss.mean()


def report(name, dist, f, w, c, m, rho_choices):
    T_star, s_star, q = solve_T_star(f, w, c)
    print(f"=== {name} ===")
    print(f"median m={m:.1f} min, window w={w:g} min, target coverage c={c}")
    print(f"s* = {s_star:.3f} min,  T* = {T_star:.3f} min  ({T_star/60:.2f} h)")
    print(f"check: P_cover(T*) analytic = {coverage(f, T_star, w):.4f}, "
          f"Monte Carlo = {monte_carlo(dist, T_star, w):.4f}")
    print(f"{'T (min)':>9} {'P_cover':>9} {'sunsets for median player m/T':>30}")
    for T in [10, 15, 20, 25, 30, 40, 60]:
        print(f"{T:>9.0f} {coverage(f, T, w):>9.3f} {m/T:>30.2f}")
    print("repetition constraints (median player sees <= rho_max sunsets):")
    for rho in rho_choices:
        T_min = m / rho
        feasible = T_min <= T_star
        rng_ = f"[{T_min:.2f}, {T_star:.2f}] min" if feasible else "EMPTY"
        print(f"  rho_max={rho:>4}: T >= {T_min:6.2f} min   feasible interval: {rng_}")
    print()
    return T_star


# ---- worked example: lognormal sessions, median 30 min ---------------------
m_main, sigma = 30.0, 0.8
main = lognorm(s=sigma, scale=m_main)  # lognormal with median = scale
f_main = main.pdf
report("Lognormal sessions (m=30 min, sigma=0.8), w=3 min",
       main, f_main, w=3.0, c=0.8, m=m_main, rho_choices=[1.0, 1.5, 2.0, 3.0])

# ---- closed-form sanity check: uniform sessions on [0, b] ------------------
b, w_u, c_u = 60.0, 3.0, 0.8
u = uniform(0.0, b)
T_u = report(f"Uniform sessions on [0,{b:.0f}], w={w_u:g} (analytic: s^2/(2b)=(1-c)(s+w))",
             u, u.pdf, w=w_u, c=c_u, m=b / 2, rho_choices=[2.0])
a_coef = 2 * b * (1 - c_u)
s_closed = (a_coef + np.sqrt(a_coef ** 2 + 8 * b * (1 - c_u) * w_u)) / 2
print(f"closed-form root s={s_closed:.3f}, T={s_closed + w_u:.3f}  (numerical {T_u:.3f})\n")

# ---- sensitivity of T* around the main example -----------------------------
print("sensitivity of T* (minutes):")
print(f"{'sigma':>7} " + " ".join(f"w={w:g}".rjust(9) for w in (2, 3, 5)))
for sig in (0.5, 0.8, 1.0):
    row = []
    for w in (2, 3, 5):
        d = lognorm(s=sig, scale=m_main)
        T_s, _, _ = solve_T_star(d.pdf, w, 0.8)
        row.append(f"{T_s:9.2f}")
    print(f"{sig:>7} " + " ".join(row))
