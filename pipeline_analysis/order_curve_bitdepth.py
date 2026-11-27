#!/usr/bin/env python3
# Pipeline-order analysis, v2.
# Phase functions / coefficients mirror scatter/src/scatter.c
# (Rayleigh 3/16pi*(1+c^2), HG Mie g=0.7, beta_r ~ lambda^-4, beta_m ~ lambda^-1),
# transmittance mirrors sun/src/sun.c.
import math

LAM = (650.0, 550.0, 450.0)
REF = 550.0

def rayleigh_phase(c):
    return (3.0 / (16.0 * math.pi)) * (1.0 + c * c)

def mie_phase(c, g=0.7):
    d = 1.0 + g * g - 2.0 * g * c
    return (1.0 - g * g) / (4.0 * math.pi * d ** 1.5)

BETA_R = tuple((REF / l) ** 4 for l in LAM)
BETA_M = tuple(REF / l for l in LAM)

E_SUN = 20.0
T_SUN = math.exp(-0.12 * 1.6)      # extinction 0.12, air mass 1.6 (sun.c)

def terms(ct):
    """Return (base, hi): base = L0 + multiple-scatter (low DR), hi = single-scatter highlight."""
    pr, pm = rayleigh_phase(ct), mie_phase(ct)
    base, hi = [], []
    for i in range(3):
        single = E_SUN * T_SUN * (BETA_R[i] * pr + 0.15 * BETA_M[i] * pm)
        multi = 0.35 * E_SUN * T_SUN * BETA_R[i] / (4.0 * math.pi)
        base.append(0.02 * BETA_R[i] + multi)
        hi.append(single)
    return base, hi

def hdr(ct):
    b, h = terms(ct)
    return tuple(x + y for x, y in zip(b, h))

# curves
def t_hard(x):  return min(x, 1.0)
def t_soft(x):  return x / (1.0 + x)          # Reinhard shoulder

# OKLab
def oklab(c):
    r, g, b = c
    l = 0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b
    m = 0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b
    s = 0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b
    l, m, s = [(v ** (1 / 3) if v > 0 else 0.0) for v in (l, m, s)]
    return (0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
            1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s)

def delta(c1, c2):
    L1, a1, b1 = oklab(c1)
    L2, a2, b2 = oklab(c2)
    dE = math.sqrt((L1 - L2) ** 2 + (a1 - a2) ** 2 + (b1 - b2) ** 2)
    C1, C2 = math.hypot(a1, b1), math.hypot(a2, b2)
    if C1 < 1e-4 or C2 < 1e-4:
        dh = 0.0
    else:
        cosd = max(-1.0, min(1.0, (a1 * a2 + b1 * b2) / (C1 * C2)))
        dh = math.degrees(math.acos(cosd))
    return dE, dh

clamp01 = lambda c: tuple(min(max(v, 0.0), 1.0) for v in c)
vadd = lambda a, b: tuple(x + y for x, y in zip(a, b))
vmap = lambda f, c: tuple(f(v) for v in c)

# ---- pipeline variants: (curve, order) 2x2, plus buffer-precision and local-map paths
def p_soft_right(ct):  return vmap(t_soft, hdr(ct))                       # reference
def p_soft_wrong(ct):
    b, h = terms(ct)
    return clamp01(vadd(vmap(t_soft, b), h))                              # map, then add scatter in LDR
def p_hard_right(ct):  return vmap(t_hard, hdr(ct))
def p_hard_wrong(ct):
    b, h = terms(ct)
    return clamp01(vadd(vmap(t_hard, b), h))

def quant(x, step): return round(x / step) * step

def p_soft_8bit(ct):   return vmap(t_soft, tuple(quant(min(v, 64.0), 64 / 255) for v in hdr(ct)))
def p_soft_16bit(ct):  # half float: 10-bit mantissa
    def qh(x):
        if x <= 0: return 0.0
        e = math.floor(math.log2(x))
        return quant(x, 2.0 ** (e - 10))
    return vmap(t_soft, tuple(qh(v) for v in hdr(ct)))

def p_local_map(ct, k=1.5):
    """8-bit pipe: tonemap base, compress ONLY the highlight term into remaining headroom."""
    b, h = terms(ct)
    out = []
    for i in range(3):
        b8 = quant(t_soft(b[i]), 1 / 255)          # base in RGBA8
        head = 1.0 - b8
        out.append(b8 + head * (h[i] / (h[i] + k)))
    return tuple(out)

ANGLES = (0, 2, 5, 10, 20, 45, 90)
ref = {d: p_soft_right(math.cos(math.radians(d))) for d in ANGLES}

variants = {
    "soft,wrong-order": p_soft_wrong,
    "hard,right-order": p_hard_right,
    "hard,wrong-order": p_hard_wrong,
    "soft,8bit-HDR":    p_soft_8bit,
    "soft,16bit-half":  p_soft_16bit,
    "8bit+local-map":   p_local_map,
}

print(f"{'variant':<18} | {'max ΔE':>7} | {'max Δh°':>7} | {'ΔE@5°':>7} | {'Δh@5°':>7} | {'ΔE@45°':>7}")
summary = {}
for name, fn in variants.items():
    worstE = worstH = 0.0
    at5 = at45 = None
    for d in ANGLES:
        ct = math.cos(math.radians(d))
        dE, dh = delta(ref[d], fn(ct))
        worstE, worstH = max(worstE, dE), max(worstH, dh)
        if d == 5:  at5 = (dE, dh)
        if d == 45: at45 = (dE, dh)
    summary[name] = (worstE, worstH)
    print(f"{name:<18} | {worstE:>7.4f} | {worstH:>7.2f} | {at5[0]:>7.4f} | {at5[1]:>7.2f} | {at45[0]:>7.4f}")

# ---- benefit decomposition
e_sw, _ = summary["soft,wrong-order"]
e_hr, h_hr = summary["hard,right-order"]
e_hw, h_hw = summary["hard,wrong-order"]
_, h_sw = summary["soft,wrong-order"]

print("\nbenefit decomposition (worst-case over aureole sweep):")
print(f"  order-swap under HARD clip:  ΔE {e_hw:.4f} -> {e_hr:.4f}  "
      f"(recovers {100 * (e_hw - e_hr) / e_hw:.1f}% of error)")
print(f"  curve-swap at RIGHT order:   ΔE {e_hr:.4f} -> 0.0000  (recovers 100%)")
print(f"  order-swap under SOFT curve: Δh {h_sw:.2f}° -> 0  (this is the order-fix benefit)")
print(f"  curve-swap at RIGHT order:   Δh {h_hr:.2f}° -> 0  (this is the curve-fix benefit)")
if h_sw > 0:
    print(f"  => curve-swap / order-swap hue benefit ratio = {h_hr / h_sw:.1f}x")

# ---- bit depth solved from step requirement
peak, step_req = 40.0, 0.005 * 2.0     # 0.5% of the multiple-scatter level (~2 HDR)
print(f"\nbit depth: range 0..{peak:.0f}, step <= {step_req:.3f} "
      f"-> fixed-point {math.log2(peak / step_req):.1f} bits; "
      f"half float relative step 2^-11 = {100 * 2**-11:.3f}% -> 16-bit sufficient")

# ---- timing @4K, 6 passes touch HDR buffer, 500 GB/s
px = 3840 * 2160
t_16 = 6 * 4 * px / 500e9 * 1e3        # +4 B/px over RGBA8, 6 passes
t_lo = 2 * 4 * px / 500e9 * 1e3        # one extra fullscreen pass (read+write RGBA8)
e16, h16 = summary["soft,16bit-half"]
elo, hlo = summary["8bit+local-map"]
print(f"\npath A (RGBA16F buffer): +{t_16:.2f} ms/frame, +{4 * px >> 20} MB, "
      f"max ΔE {e16:.5f}, max Δh {h16:.3f}°")
print(f"path B (local map pass): +{t_lo:.2f} ms/frame, +{4 * px >> 20} MB temp, "
      f"max ΔE {elo:.4f}, max Δh {hlo:.2f}°")

# ---- where does the hue error actually live? chroma-weighted hue difference
def detail(ct):
    L, a, b = oklab(ct)
    return L, a, b, math.hypot(a, b)

def dH(c1, c2):
    L1, a1, b1 = oklab(c1); L2, a2, b2 = oklab(c2)
    C1, C2 = math.hypot(a1, b1), math.hypot(a2, b2)
    dE, dh = delta(c1, c2)
    return dE, dh, 2 * math.sqrt(C1 * C2) * math.sin(math.radians(dh) / 2), max(C1, C2)

print("\nper-angle detail (ΔH = chroma-weighted hue diff, C = ref chroma):")
print(f"{'variant':<18} {'ang':>4} | {'ΔE':>7} {'Δh°':>7} {'ΔH':>7} {'C_ref':>7}")
for name in ("soft,wrong-order", "hard,right-order", "8bit+local-map"):
    fn = variants[name]
    for d in ANGLES:
        ct = math.cos(math.radians(d))
        dE, dh, dHv, C = dH(ref[d], fn(ct))
        print(f"{name:<18} {d:>3}° | {dE:>7.4f} {dh:>7.2f} {dHv:>7.4f} {C:>7.4f}")
    print()
