#!/usr/bin/env python3
"""Sweep particle radius to show how the blue/red selectivity and the
chromaticity shift evolve across the Rayleigh -> Mie transition."""
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nlc_derive import (  # noqa: E402
    cie_xyz_cmf,
    ciede2000,
    de76,
    integrate_xyz,
    mie_csca_physical,
    planck,
    spectrum_to_color,
)

lam = np.arange(380.0, 760.01, 2.0)
solar = planck(lam, 5778.0)
m_ice = complex(1.31, 0.0)
src_white = integrate_xyz(lam, solar)
src_white = src_white / src_white[1]
white = spectrum_to_color(lam, solar, src_white)

radii = np.linspace(10.0, 90.0, 81)
ratio = []
d00 = []
d76 = []
x_at_450 = []
for r in radii:
    cb = mie_csca_physical(r, 450.0, m_ice)
    cr = mie_csca_physical(r, 650.0, m_ice)
    ratio.append(cb / cr)
    x_at_450.append(2 * math.pi * r / 450.0)
    csca = np.array([mie_csca_physical(r, L, m_ice) for L in lam])
    col = spectrum_to_color(lam, solar * csca, src_white)
    d00.append(ciede2000(col["Lab"], white["Lab"]))
    d76.append(de76(col["Lab"], white["Lab"]))

ratio = np.array(ratio)
d00 = np.array(d00)
d76 = np.array(d76)
x_at_450 = np.array(x_at_450)
ray4 = (650.0 / 450.0) ** 4

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

ax1.plot(radii, ratio, lw=2, label="Mie $C_{sca}(450)/C_{sca}(650)$")
ax1.axhline(ray4, color="grey", ls="--", lw=1.2,
            label=f"pure Rayleigh $\\lambda^{{-4}}$ = {ray4:.2f}")
for r, name in [(20, "small 20"), (40, "medium 40"), (70, "large 70")]:
    ax1.axvline(r, color="crimson", ls=":", lw=1)
    ax1.annotate(name, (r, ax1.get_ylim()[0]), rotation=90,
                 fontsize=8, va="bottom", ha="right", color="crimson")
ax1.set_xlabel("particle radius r (nm)")
ax1.set_ylabel("blue/red scattering ratio")
ax1.set_title("Wavelength selectivity vs particle size")
ax1.legend(fontsize=8)
ax1.grid(alpha=0.3)

ax2.plot(x_at_450, d00, lw=2, label="CIEDE2000 vs white")
ax2.plot(x_at_450, d76, lw=1.4, ls="--", label="CIE76 vs white")
ax2.axhline(5.0, color="green", ls="--", lw=1.2,
            label="eye gate dE00 = 5")
ax2.set_xlabel("size parameter x = 2πr/λ (at 450 nm)")
ax2.set_ylabel("chromaticity difference ΔE")
ax2.set_title("Electric-blue distinguishability")
ax2.legend(fontsize=8)
ax2.grid(alpha=0.3)

fig.suptitle("Noctilucent cloud ice grains: size drives the blue color shift",
             fontsize=11)
fig.tight_layout()
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "results", "size_sweep.png")
fig.savefig(out, dpi=140)
print("wrote", out)

# print the three design bins from the continuous sweep for cross-check
for r in (20.0, 40.0, 70.0):
    i = int(np.argmin(abs(radii - r)))
    print(f"r={r:>4.0f}nm x450={x_at_450[i]:.3f} B/R={ratio[i]:.3f} "
          f"dE00={d00[i]:.2f} dE76={d76[i]:.2f}")
print("ratio min/max over sweep:", ratio.min().round(3), ratio.max().round(3))
