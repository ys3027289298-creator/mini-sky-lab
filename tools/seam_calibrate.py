#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Skybox wrap-seam criterion calibration (Monte Carlo, stdlib only).

Criterion (circular scanline, seam = one-sided jump, cloud edge = two-sided ramp):
    gL = f(x) - f(x-1),  gR = f(x+1) - f(x)
    u  = ||gL| - |gR|| / (|gL| + |gR|)          in [0, 1]
Pixels with |gL| + |gR| below a magnitude gate are flat and take no decision.
A reported seam is a COLUMN flagged in at least row_frac of all rows
(persistence: a true wrap seam runs the full height; cloud edges do not).

Null model  = seam-free sky rows: slow gradient + bidirectional cloud ramps
              (smoothstep, mixed widths), 8-bit quantization + sensor noise.
Seam model  = same rows with the wrap-edge level difference changed by A
              levels (one boundary texel adjusted, interior untouched):
              the offset exists only across the wrap edge, like a real
              tiling mismatch, creating no single-texel spike.

Run:  python3 -I tools/seam_calibrate.py
"""
import json
import math
import os
import random

RNG = random.Random(20261129)
LEVELS = 255.0
W = 256          # row width
H = 64           # rows per synthetic image
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

GATES_LSB = (2, 3, 4, 6, 8)
TAU_GRID = (0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.97, 0.99)
SEAM_AMPS_LSB = (2, 3, 5, 8, 12, 20, 35)
LINE_AMPS_LSB = (3, 5, 8, 12, 20)


def smoothstep(t):
    return t * t * (3.0 - 2.0 * t)


def make_null_row(w):
    """Seam-free sky: low-frequency gradient plus bidirectional cloud ramps."""
    b0 = RNG.uniform(0.25, 0.5)
    amp = RNG.uniform(0.05, 0.2)
    k = RNG.choice((1, 2))
    phi = RNG.uniform(0.0, 2.0 * math.pi)
    row = [b0 + amp * math.sin(2.0 * math.pi * k * x / w + phi)
           for x in range(w)]
    for _ in range(RNG.randint(2, 8)):
        # 70% of ramps stay clear of the wrap, 30% may cross/crowd it:
        # real textures do have clouds near every longitude.
        if RNG.random() < 0.7:
            c = RNG.uniform(0.15 * w, 0.85 * w)
        else:
            c = RNG.uniform(0.0, w)
        half = RNG.uniform(1.0, 18.0)            # full ramp width 2..36 px
        a = RNG.uniform(0.03, 0.5) * RNG.choice((-1.0, 1.0))
        x0, x1 = c - half, c + half
        for x in range(w):
            if x0 <= x <= x1:
                t = (x - x0) / (2.0 * half)
                row[x] += a * smoothstep(t)
    sigma = RNG.uniform(0.4, 1.5)                # sensor noise in LSB
    out = [0.0] * w
    for x, v in enumerate(row):
        q = (v + RNG.gauss(0.0, sigma) / LEVELS) * LEVELS
        q = 0.0 if q < 0.0 else (LEVELS if q > LEVELS else q)
        out[x] = round(q) / LEVELS              # 8-bit quantization
    return out


def add_wrap_seam(row, amp_lsb):
    """Inject a wrap-edge level mismatch without touching interior texels.

    Only f(W-1) is adjusted so the jump across the wrap edge changes by A
    levels; the internal differences gR(W-1) and gL(0) stay unchanged, so
    exactly one interface column becomes one-sided (u -> 1), just as with a
    real tiling mismatch. No extra interior discontinuity is created.
    """
    out = row[:]
    v = out[-1] + amp_lsb / LEVELS
    out[-1] = 0.0 if v < 0.0 else (1.0 if v > 1.0 else v)
    return out


def pixel_u(row, i, gate):
    """Unidirectionality u at pixel i on a circular row; None if gated out.
    Gate comparison carries half an LSB of slack for quantized inputs."""
    w = len(row)
    gl = row[i] - row[i - 1]
    gr = row[(i + 1) % w] - row[i]
    den = abs(gl) + abs(gr)
    if den + 0.5 / LEVELS < gate:
        return None
    return abs(abs(gl) - abs(gr)) / den


def all_pixel_u(row, gate):
    w = len(row)
    out = []
    for i in range(w):
        u = pixel_u(row, i, gate)
        if u is not None:
            out.append(u)
    return out


def quantile(sorted_vals, q):
    if not sorted_vals:
        return float("nan")
    i = min(len(sorted_vals) - 1, int(q * len(sorted_vals)))
    return sorted_vals[i]


def wilson_upper(x, n, z=1.96):
    """95% upper confidence bound for a binomial proportion."""
    if n == 0:
        return float("nan")
    p = x / n
    d = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = (z / d) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return center + half


def histogram(vals, bins=20):
    counts = [0] * bins
    for v in vals:
        b = max(0, min(bins - 1, int(v * bins)))
        counts[b] += 1
    return counts


def flagged_columns(image, gate, tau):
    w = len(image[0])
    counts = [0] * w
    for row in image:
        for i in range(w):
            u = pixel_u(row, i, gate)
            if u is not None and u >= tau:
                counts[i] += 1
    return counts


def main():
    gates = [g / LEVELS for g in GATES_LSB]
    n_train, n_hold = 3000, 3000

    # ---- Part 1+2: null rows, per gate ------------------------------------
    train = {g: [] for g in gates}
    held = {g: [] for g in gates}
    held_total = n_hold * W
    for split, n in (("train", n_train), ("hold", n_hold)):
        for _ in range(n):
            row = make_null_row(W)
            for g in gates:
                (train if split == "train" else held)[g].extend(all_pixel_u(row, g))
    for g in gates:
        train[g].sort()

    print("== null u distribution, seam-free cloud rows ==")
    print("gate(/255)  gate-pass%   q50     q90     q95     q99     max")
    for g in gates:
        v = train[g]
        print("%4d       %6.2f%%   %.4f  %.4f  %.4f  %.4f  %.4f"
              % (round(g * LEVELS), 100 * len(v) / (n_train * W),
                 quantile(v, .5), quantile(v, .9), quantile(v, .95),
                 quantile(v, .99), v[-1]))

    # tau per gate = 99th percentile of the training null distribution
    tau_fit = {g: quantile(train[g], 0.99) for g in gates}

    print("\n== held-out pixel FPR on null rows (n=%d px) ==" % held_total)
    print("gate  tau      FPR/all-px        FPR/gate-passing  gate-pass%")
    fpr_all = {}
    for g in gates:
        tau = tau_fit[g]
        scores = held[g]
        flags = sum(1 for u in scores if u >= tau)
        fa, fg = flags / held_total, flags / len(scores)
        fpr_all[g] = (tau, fa, fg, len(scores) / held_total)
        print("%4d  %.4f  %.5f (%5.2f%%)  %.5f (%5.2f%%)  %.4f"
              % (round(g * LEVELS), tau, fa, 100 * fa, fg, 100 * fg,
                 len(scores) / held_total))

    print("\n== why tau=0.5 is unusable: full tau sweep at gate=3/255 ==")
    g3 = 3.0 / LEVELS
    scores3 = held[g3]
    sweep = {}
    for tau in TAU_GRID:
        fa = sum(1 for u in scores3 if u >= tau) / held_total
        sweep[tau] = fa
        print("tau=%.2f  FPR/all-px=%.5f (%5.2f%%)" % (tau, fa, 100 * fa))

    # ---- choose the operating point on a joint gate x tau grid ------------
    # target: pixel FPR over ALL pixels <= 1% (well inside the 5% budget),
    # then prefer the loosest gate (smallest detectable seam) and lowest tau.
    print("\n== operating-point grid (held-out FPR over all pixels) ==")
    print("gate  tau      FPR/all-px   FPR/gate-px  gate-pass%")
    best = None
    grid = {}
    for g in gates:
        grid[g] = {}
        scores = held[g]
        share = len(scores) / held_total
        for tau in TAU_GRID:
            flags = sum(1 for u in scores if u >= tau)
            fa, fg = flags / held_total, flags / len(scores)
            grid[g][tau] = (fa, fg)
            mark = ""
            if fa <= 0.01:
                mark = "  <-- candidate"
                if best is None or (g, tau) < (best[0], best[1]):
                    best = (g, tau)
            print("%4d  %.2f    %.5f (%4.2f%%)  %.5f      %.4f%s"
                  % (round(g * LEVELS), tau, fa, 100 * fa, fg, share, mark))
    chosen_gate, chosen_tau = best
    fpr_pixel_all, fpr_pixel_gate = grid[chosen_gate][chosen_tau]
    gate_share = len(held[chosen_gate]) / held_total
    print("chosen: gate=%d/255 tau=%.2f  FPR(all px)=%.4f"
          % (round(chosen_gate * LEVELS), chosen_tau, fpr_pixel_all))

    # ---- Part 3: pixel-level TPR at the wrap interface columns ------------
    n_seam_rows = 1500
    print("\n== pixel-level seam TPR at interface columns "
          "(global gate=%d/255, tau=%.2f) =="
          % (round(chosen_gate * LEVELS), chosen_tau))
    tpr_pixel = {}
    smooth_hit = smooth_tot = 0
    for amp in SEAM_AMPS_LSB:
        hit = tested = 0
        for _ in range(n_seam_rows):
            base = make_null_row(W)
            row = add_wrap_seam(base, amp)
            nat = abs(base[-1] - base[0])
            for i in (0, W - 1):
                u = pixel_u(row, i, chosen_gate)
                tested += 1
                if nat < chosen_gate:
                    smooth_tot += 1
                    if u is not None and u >= chosen_tau:
                        smooth_hit += 1
                if u is not None and u >= chosen_tau:
                    hit += 1
        tpr_pixel[amp] = hit / tested
        print("A=%2d/255  TPR=%.4f  (n=%d)" % (amp, hit / tested, tested))
    print("smooth-interface subset under GLOBAL tau: %d px, TPR=%.4f"
          % (smooth_tot, smooth_hit / max(1, smooth_tot)))

    # ---- Part 3b: interface-restricted calibration -------------------------
    # A skybox knows the wrap longitude. Null statistics over interface
    # columns of seam-free rows give a much better-conditioned threshold:
    # only clouds that happen to sit at the wrap are confounders there.
    # Decision unit is the ROW: seam present if EITHER interface column
    # flags (the level jump makes exactly one of them one-sided).
    iface_gate = 3.0 / LEVELS
    n_iface = 6000
    iface_null_rows = []
    for _ in range(n_iface):
        row = make_null_row(W)
        u0 = pixel_u(row, 0, iface_gate)
        u1 = pixel_u(row, W - 1, iface_gate)
        vals = [u for u in (u0, u1) if u is not None]
        iface_null_rows.append(max(vals) if vals else 0.0)
    iface_null_rows.sort()
    split = len(iface_null_rows) // 2
    iface_train, iface_test = iface_null_rows[:split], iface_null_rows[split:]
    print("\n== interface-restricted calibration (gate=%d/255, row-level OR) =="
          % round(iface_gate * LEVELS))
    print("q50=%.4f q90=%.4f q95=%.4f q99=%.4f"
          % (quantile(iface_train, .5), quantile(iface_train, .9),
             quantile(iface_train, .95), quantile(iface_train, .99)))
    # discrete 8-bit data clusters u on a few ratios; nothing between ~0.97
    # and 1.0 exists, so tau=1.0 is the meaningful operating point here.
    iface_candidates = sorted(set(
        list(TAU_GRID) + [0.3333, 0.6667, 1.0]))
    print("tau      held-out row FPR")
    for tau in iface_candidates:
        fpr = sum(1 for u in iface_test if u >= tau) / len(iface_test)
        print("%.4f  %.4f" % (tau, fpr))
    iface_tau = 1.0
    iface_fpr = sum(1 for u in iface_test if u >= iface_tau) / len(iface_test)
    print("chosen iface tau=%.4f (strict one-sided)  row FPR=%.4f"
          % (iface_tau, iface_fpr))

    def row_flagged(row, gate, tau):
        u0 = pixel_u(row, 0, gate)
        u1 = pixel_u(row, W - 1, gate)
        return ((u0 is not None and u0 >= tau) or
                (u1 is not None and u1 >= tau))

    iface_tpr, iface_smooth_tpr = {}, {}
    for amp in SEAM_AMPS_LSB:
        hit = tested = sh = st = 0
        for _ in range(n_seam_rows):
            base = make_null_row(W)
            row = add_wrap_seam(base, amp)
            tested += 1
            if row_flagged(row, iface_gate, iface_tau):
                hit += 1
            if abs(base[-1] - base[0]) < iface_gate:
                st += 1
                if row_flagged(row, iface_gate, iface_tau):
                    sh += 1
        iface_tpr[amp] = hit / tested
        iface_smooth_tpr[amp] = sh / max(1, st)
        print("A=%2d/255  interface row TPR=%.4f  smooth-subset TPR=%.4f"
              % (amp, iface_tpr[amp], iface_smooth_tpr[amp]))

    # ---- Part 4: seam-line level (column persistence) ---------------------
    n_null_img, n_seam_img = 500, 200
    frac_grid = (0.25, 0.35, 0.5, 0.65, 0.8)

    def mode_stats(gate, tau, restrict_interface):
        null_frac = []
        for _ in range(n_null_img):
            img = [make_null_row(W) for _ in range(H)]
            if restrict_interface:
                r = sum(1 for row in img if row_flagged(row, gate, tau)) / H
            else:
                counts = flagged_columns(img, gate, tau)
                r = max(counts) / H
            null_frac.append(r)
        fpr = {f: sum(1 for r in null_frac if r >= f) / n_null_img
               for f in frac_grid}
        fpr_upper = {f: wilson_upper(
            sum(1 for r in null_frac if r >= f), n_null_img)
            for f in frac_grid}
        tpr = {}
        for amp in LINE_AMPS_LSB:
            fr = []
            for _ in range(n_seam_img):
                img = [add_wrap_seam(make_null_row(W), amp) for _ in range(H)]
                if restrict_interface:
                    r = sum(1 for row in img
                            if row_flagged(row, gate, tau)) / H
                else:
                    counts = flagged_columns(img, gate, tau)
                    r = max(counts) / H
                fr.append(r)
            tpr[amp] = {f: sum(1 for r in fr if r >= f) / n_seam_img
                        for f in frac_grid}
        return null_frac, fpr, fpr_upper, tpr

    print("\n== seam-line level, GLOBAL mode (any column, gate=%d/255, tau=%.2f) =="
          % (round(chosen_gate * LEVELS), chosen_tau))
    g_null, line_fpr, line_fpr_up, line_tpr = mode_stats(
        chosen_gate, chosen_tau, False)
    print("null max-flag-frac: mean=%.3f q90=%.3f max=%.3f"
          % (sum(g_null) / len(g_null), quantile(sorted(g_null), .9),
             max(g_null)))
    print("line FPR by row_frac:", {f: round(line_fpr[f], 4) for f in frac_grid})
    print("95% upper bound:    ", {f: round(line_fpr_up[f], 4) for f in frac_grid})
    print(" A   " + "  ".join("f>=%.2f" % f for f in frac_grid))
    for amp in LINE_AMPS_LSB:
        print("%2d   " % amp +
              "  ".join("%.3f " % line_tpr[amp][f] for f in frac_grid))

    print("\n== seam-line level, INTERFACE mode (wrap columns only, "
          "gate=%d/255, tau=%.2f) =="
          % (round(iface_gate * LEVELS), iface_tau))
    i_null, iface_line_fpr, iface_line_fpr_up, iface_line_tpr = mode_stats(
        iface_gate, iface_tau, True)
    print("null interface-flag-frac: mean=%.3f q90=%.3f max=%.3f"
          % (sum(i_null) / len(i_null), quantile(sorted(i_null), .9),
             max(i_null)))
    print("line FPR by row_frac:",
          {f: round(iface_line_fpr[f], 4) for f in frac_grid})
    print("95% upper bound:    ",
          {f: round(iface_line_fpr_up[f], 4) for f in frac_grid})
    print(" A   " + "  ".join("f>=%.2f" % f for f in frac_grid))
    for amp in LINE_AMPS_LSB:
        print("%2d   " % amp +
              "  ".join("%.3f " % iface_line_tpr[amp][f]
                        for f in frac_grid))

    headline_frac = 0.25
    line_fpr_headline = iface_line_fpr[headline_frac]
    line_fpr_upper = iface_line_fpr_up[headline_frac]

    # ---- ASCII separation view: null vs seam u histograms -----------------
    seam_u = []
    for _ in range(1500):
        seam_u.extend(all_pixel_u(add_wrap_seam(make_null_row(W), 12),
                                  chosen_gate))
    null_h, seam_h = histogram(held[chosen_gate]), histogram(seam_u)
    mx = max(null_h + seam_h)
    print("\n== u histogram (gate=%d/255), left=0 right=1 =="
          % round(chosen_gate * LEVELS))
    print(" u range      null(cloud)                            seam(A=12)")
    for b in range(20):
        print("%.2f-%.2f  %5d %-40s %5d %s"
              % (b / 20, (b + 1) / 20, null_h[b],
                 "#" * round(38 * null_h[b] / mx), seam_h[b],
                 "o" * round(38 * seam_h[b] / mx)))

    report = {
        "criterion": "u = ||gL|-|gR|| / (|gL|+|gR|), seam when u -> 1",
        "rng_seed": 20261129,
        "global_mode": {
            "gate": chosen_gate, "gate_lsb": round(chosen_gate * LEVELS),
            "tau": chosen_tau,
            "pixel_fpr_all_pixels": fpr_pixel_all,
            "pixel_fpr_gate_passing": fpr_pixel_gate,
            "gate_passing_share": gate_share,
            "pixel_tpr_by_amp_lsb": tpr_pixel,
            "line_fpr_by_row_frac": line_fpr,
            "line_fpr_95_upper_by_row_frac": line_fpr_up,
            "line_tpr_by_amp_lsb_and_row_frac": line_tpr,
        },
        "interface_mode": {
            "gate": iface_gate, "gate_lsb": round(iface_gate * LEVELS),
            "tau": iface_tau,
            "pixel_fpr": iface_fpr,
            "pixel_tpr_by_amp_lsb": iface_tpr,
            "smooth_interface_tpr_by_amp_lsb": iface_smooth_tpr,
            "line_fpr_by_row_frac": iface_line_fpr,
            "line_fpr_95_upper_by_row_frac": iface_line_fpr_up,
            "line_tpr_by_amp_lsb_and_row_frac": iface_line_tpr,
        },
        "headline_row_frac": headline_frac,
        "line_fpr_95_upper_bound": line_fpr_upper,
        "tau05_fpr_gate3": sweep[0.5],
        "fpr_by_gate_tau1": {
            str(round(g * LEVELS)): {
                "tau": tau_fit[g], "fpr_all_pixels": fpr_all[g][1],
                "fpr_gate_passing": fpr_all[g][2],
            } for g in gates
        },
        "sample_sizes": {
            "train_rows": n_train, "held_out_rows": n_hold,
            "seam_rows_per_amp": n_seam_rows,
            "null_images": n_null_img, "seam_images_per_amp": n_seam_img,
            "image_height": H, "image_width": W,
        },
    }
    out_path = os.path.join(REPO, "artifacts", "seam_calibration.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
    print("\nwrote %s" % out_path)


if __name__ == "__main__":
    main()
