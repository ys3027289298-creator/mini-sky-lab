#!/usr/bin/env python3
"""Clean Monte Carlo cross-check with parameters aligned explicitly."""
import math
import random
import importlib.util

spec = importlib.util.spec_from_file_location(
    "ts", "/home/ys/feedback/uidreczz28eeqry98QY/analysis/tone_switch.py")
ts = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ts)

N = 8_000_000
CASES = [
    # (label, log-mean m, sigma s, x0, k)
    ("sunny body", math.log(0.35), 0.45, 0.70, 0.45),
    ("sunny body", math.log(0.35), 0.45, 0.60, 0.80),
    ("sunny tail", math.log(6.00), 0.35, 0.70, 0.45),
    ("sunrise body", math.log(0.42), 0.55, 0.70, 0.45),
    ("sunrise tail", math.log(2.20), 0.60, 0.70, 0.45),
    ("fog body", math.log(0.62), 0.28, 0.60, 0.80),
]

for label, m, s, x0, k in CASES:
    rng = random.Random(12345)
    ls = q = ei = 0.0
    for _ in range(N):
        x = math.exp(m + s * rng.gauss(0.0, 1.0))
        if x > x0:
            q += 1
            ei += math.exp(-(x - x0) / k)
            ls += (x - x0) - k * (1 - math.exp(-(x - x0) / k))
    # analytic single-component sky (tail weight 0)
    sky = ts.Sky("t", (1.0, math.exp(m), s), (1e-12, 2.0, 0.3))
    ls_a, _ = ts.soft_shift_and_gap(sky, x0, k)
    q_a = 1.0 - ts.ln_cdf(x0, m, s)
    ei_a = ts.ln_shifted_exp_int(x0, math.inf, k, m, s, x0)
    print(f"{label:13s} m={m:6.3f} s={s:.2f} x0={x0} k={k}")
    print(f"   Q : MC={q/N:.6f} ana={q_a:.6f} | "
          f"EI: MC={ei/N:.6f} ana={ei_a:.6f} | "
          f"Ls: MC={ls/N:.6f} ana={ls_a:.6f}")
