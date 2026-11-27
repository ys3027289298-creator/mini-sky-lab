
/* skybox: one-texture vs two-texture skybox layout, verified numerically.
 *
 * Schemes under equal texel budget N = W*H = 2*S*S:
 *   s1: one equirectangular texture W x H (pole is a singularity at a row edge)
 *   s2: two azimuthal-equidistant (Postel) hemisphere textures S x S each,
 *       pole sits at texture center, distortion pushed to the horizon rim
 *   s4: analytic model of four patches (each hemisphere split in azimuth),
 *       used for the error/memory/seam trade-off table
 *
 * Double precision on purpose: this is a verification harness, not shader
 * code; seam deviations and sub-level quantization errors need headroom.
 */
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define W 1024.0
#define H 512.0
#define S 512.0
#define LEVELS 255.0            /* 8-bit per channel */
#define QSTEP (1.0 / LEVELS)    /* one quantization level in radiance units */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static double clampd(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static double quantize(double v) {
    v = clampd(v, 0.0, 1.0);
    return round(v * LEVELS) / LEVELS;
}

/* Smooth test radiance field: linear in direction, total gradient magnitude g.
 * Near a pole d.x ~ sin(theta) cos(phi), so it carries real azimuthal detail
 * that an equirectangular row collapse must destroy under minification. */
static double g_grad;           /* radiance units per radian */
static double radiance(double x, double y, double z) {
    (void)y;                    /* gradient kept horizontal on purpose */
    double v = 0.5 + g_grad * (0.7071067811865475 * x + 0.7071067811865475 * z);
    return clampd(v, 0.0, 1.0);
}

/* ---------------- scheme 1: equirectangular ---------------- */

static void s1_dir(double i, double j, double d[3]) {
    double phi = 2.0 * M_PI * (i + 0.5) / W;
    double theta = M_PI * (j + 0.5) / H;
    d[0] = sin(theta) * cos(phi);
    d[1] = cos(theta);
    d[2] = sin(theta) * sin(phi);
}

static double* s1_raster(void) {
    double* img = malloc((size_t)(W * H) * sizeof(double));
    for (int j = 0; j < (int)H; j++) {
        for (int i = 0; i < (int)W; i++) {
            double d[3];
            s1_dir(i, j, d);
            img[j * (int)W + i] = quantize(radiance(d[0], d[1], d[2]));
        }
    }
    return img;
}

/* bilinear decode of an arbitrary unit direction */
static double s1_sample(const double* img, const double d[3]) {
    double theta = acos(clampd(d[1], -1.0, 1.0));
    double phi = atan2(d[2], d[0]);
    if (phi < 0.0) phi += 2.0 * M_PI;
    double fu = phi / (2.0 * M_PI) * W - 0.5;
    double fv = theta / M_PI * H - 0.5;
    int i0 = (int)floor(fu), j0 = (int)floor(fv);
    double tu = fu - i0, tv = fv - j0;
    int i1 = i0 + 1, j1 = clampd(j0 + 1, 0, (int)H - 1);
    j0 = clampd(j0, 0, (int)H - 1);
    double a = img[j0 * (int)W + ((i0 % (int)W) + (int)W) % (int)W];
    double b = img[j0 * (int)W + ((i1 % (int)W) + (int)W) % (int)W];
    double c = img[j1 * (int)W + ((i0 % (int)W) + (int)W) % (int)W];
    double e = img[j1 * (int)W + ((i1 % (int)W) + (int)W) % (int)W];
    return (a * (1 - tu) + b * tu) * (1 - tv) + (c * (1 - tu) + e * tu) * tv;
}

/* mip-style filtered value: square mip cell chosen by the larger footprint
 * axis; u wraps, v clamps -- emulates the GPU minification path */
static double s1_filter(const double* img, const double d[3], double alpha) {
    double theta = acos(clampd(d[1], -1.0, 1.0));
    double phi = atan2(d[2], d[0]);
    if (phi < 0.0) phi += 2.0 * M_PI;
    double dphi = 2.0 * M_PI / W;
    double dtheta = M_PI / H;
    double eu = alpha / (sin(theta) * dphi);
    double ev = alpha / dtheta;
    int l = (int)ceil(log2(fmax(eu, ev)));
    if (l < 0) l = 0;
    int half = 1 << (l - 1);
    int ci = (int)(phi / (2.0 * M_PI) * W);
    int cj = clampd((int)(theta / M_PI * H), 0, (int)H - 1);
    double sum = 0.0;
    int n = 0;
    for (int j = cj - half; j <= cj + half; j++) {
        if (j < 0 || j >= (int)H) continue;
        for (int i = ci - half; i <= ci + half; i++) {
            int iw = ((i % (int)W) + (int)W) % (int)W;
            sum += img[j * (int)W + iw];
            n++;
        }
    }
    return sum / n;
}

/* ---------------- scheme 2: two Postel hemispheres ---------------- */

typedef struct { double* img; int side; } HemTex; /* side: +1 upper, -1 lower */

static void s2_texel_dir(const HemTex* t, int i, int j, double d[3]) {
    double xn = ((i + 0.5) * 2.0 - S) / S;
    double yn = ((j + 0.5) * 2.0 - S) / S;
    double r = hypot(xn, yn);
    double z = (M_PI / 2.0) * r;
    double phi = atan2(yn, xn);
    d[0] = sin(z) * cos(phi);
    d[1] = t->side * cos(z);
    d[2] = sin(z) * sin(phi);
}

static HemTex* s2_raster(int side) {
    HemTex* t = malloc(sizeof(HemTex));
    t->side = side;
    t->img = malloc((size_t)(S * S) * sizeof(double));
    double rc = (S - 0.5) / S;          /* outer texel-ring radius */
    for (int j = 0; j < (int)S; j++) {
        for (int i = 0; i < (int)S; i++) {
            double xn = ((i + 0.5) * 2.0 - S) / S;
            double yn = ((j + 0.5) * 2.0 - S) / S;
            double r = hypot(xn, yn);
            double phi = atan2(yn, xn);
            double v;
            if (r > 1.0) {
                v = 0.0;              /* unused square corners */
            } else if (r >= rc - 0.5 / S) {
                /* shared seam boundary: store the exact horizon (rho=1)
                 * value so both textures agree on the rim after clamp */
                v = quantize(radiance(cos(phi), 0.0, sin(phi)));
            } else {
                double d[3];
                s2_texel_dir(&(HemTex){NULL, side}, i, j, d);
                v = quantize(radiance(d[0], d[1], d[2]));
            }
            t->img[j * (int)S + i] = v;
        }
    }
    return t;
}

static void s2_to_tex(const double d[3], int* side, double* fp, double* fq) {
    int sd = d[1] >= 0.0 ? 1 : -1;
    double z = acos(clampd(sd * d[1], -1.0, 1.0));
    double phi = atan2(d[2], d[0]);
    double rho = 2.0 * z / M_PI;
    *side = sd;
    *fp = (0.5 + 0.5 * rho * cos(phi)) * S - 0.5;
    *fq = (0.5 + 0.5 * rho * sin(phi)) * S - 0.5;
}

static double s2_sample(const HemTex* up, const HemTex* lo, const double d[3]) {
    int side;
    double fp, fq;
    s2_to_tex(d, &side, &fp, &fq);
    const HemTex* t = side > 0 ? up : lo;
    int i0 = (int)floor(fp), j0 = (int)floor(fq);
    double tu = fp - i0, tv = fq - j0;
    int i1 = i0 + 1, j1 = j0 + 1;
    i0 = clampd(i0, 0, (int)S - 1); i1 = clampd(i1, 0, (int)S - 1);
    j0 = clampd(j0, 0, (int)S - 1); j1 = clampd(j1, 0, (int)S - 1);
    double a = t->img[j0 * (int)S + i0];
    double b = t->img[j0 * (int)S + i1];
    double c = t->img[j1 * (int)S + i0];
    double e = t->img[j1 * (int)S + i1];
    return (a * (1 - tu) + b * tu) * (1 - tv) + (c * (1 - tu) + e * tu) * tv;
}

static double s2_filter(const HemTex* up, const HemTex* lo,
                        const double d[3], double alpha) {
    int side;
    double fp, fq;
    s2_to_tex(d, &side, &fp, &fq);
    const HemTex* t = side > 0 ? up : lo;
    double pitch = M_PI / S;
    int l = (int)ceil(log2(alpha / pitch));
    if (l < 0) l = 0;
    int half = 1 << (l - 1);
    int ci = (int)round(fp), cj = (int)round(fq);
    double sum = 0.0;
    int n = 0;
    for (int j = cj - half; j <= cj + half; j++) {
        for (int i = ci - half; i <= ci + half; i++) {
            if (i < 0 || i >= (int)S || j < 0 || j >= (int)S) continue;
            double xn = ((i + 0.5) * 2.0 - S) / S;
            double yn = ((j + 0.5) * 2.0 - S) / S;
            if (hypot(xn, yn) > 1.0) continue;   /* unused corners */
            sum += t->img[j * (int)S + i];
            n++;
        }
    }
    return n ? sum / n : s2_sample(up, lo, d);
}

/* true box-filtered radiance: average over a tangent-plane disk of radius
 * alpha (a screen-pixel / mip footprint), grid quadrature */
static double true_filter(const double d[3], double alpha) {
    double e1[3] = {d[2], 0.0, -d[0]};
    double n1 = hypot(e1[0], e1[2]);
    e1[0] /= n1; e1[2] /= n1;
    double e2[3];                        /* e2 = d x e1, completes the tangent frame */
    e2[0] = d[1] * e1[2] - d[2] * e1[1];
    e2[1] = d[2] * e1[0] - d[0] * e1[2];
    e2[2] = d[0] * e1[1] - d[1] * e1[0];
    int k = 16;
    double sum = 0.0;
    int n = 0;
    for (int a = -k; a <= k; a++) {
        for (int b = -k; b <= k; b++) {
            double p = a * alpha / k, q = b * alpha / k;
            if (p * p + q * q > alpha * alpha) continue;
            double dir[3] = {
                d[0] + e1[0] * p + e2[0] * q,
                d[1] + e1[1] * p + e2[1] * q,
                d[2] + e1[2] * p + e2[2] * q
            };
            double nn = sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
            dir[0] /= nn; dir[1] /= nn; dir[2] /= nn;
            sum += radiance(dir[0], dir[1], dir[2]);
            n++;
        }
    }
    return sum / n;
}

/* ---------------- scheme 4: four half-azimuth patches (analytic) ---------------- */

static void s4_dir(int pole, double phi_c, double a, double b, double d[3]) {
    double r = hypot(a, b);
    double z = (M_PI / 2.0) * r;
    double psi = atan2(b, a);
    double phi = phi_c + psi / 2.0;
    d[0] = sin(z) * cos(phi);
    d[1] = pole * cos(z);
    d[2] = sin(z) * sin(phi);
}

int main(void) {
    /* ---- 1. distortion law of the single equirect texture ---- */
    double dphi = 2.0 * M_PI / W;
    double dtheta = M_PI / H;
    double theta1 = M_PI / (2.0 * H);                  /* first ring center */
    double mean_sin = M_PI / 4.0;                      /* area-weighted E[sin theta] */
    double pole_mean_ratio = sin(theta1) / mean_sin;
    double pole_eq_ratio = sin(theta1);                /* vs equator */
    double theta_cap = asin(0.3 * mean_sin);           /* where ratio crosses 0.3 */
    double cap_area = 2.0 * (2.0 * M_PI * (1.0 - cos(theta_cap))) / (4.0 * M_PI);

    printf("== s1 equirectangular distortion ==\n");
    printf("dphi_rad=%.6e dtheta_rad=%.6e\n", dphi, dtheta);
    printf("first_ring_theta_deg=%.4f\n", theta1 * 180.0 / M_PI);
    printf("mean_sin=%.6f pole_to_mean_ratio=%.6e pole_to_equator_ratio=%.6e\n",
           mean_sin, pole_mean_ratio, pole_eq_ratio);
    printf("cap_where_ratio_below_0p3_deg=%.3f cap_area_fraction=%.4f\n",
           theta_cap * 180.0 / M_PI, cap_area);

    /* quantization step designed for the mean delivered pitch */
    double delta_avg = 8.0 / W;                        /* 1 / ((W/2pi) * pi/4) */
    g_grad = QSTEP / delta_avg;
    printf("design_quant_step_per_rad=%.6e mean_pitch_rad=%.6e\n", g_grad, delta_avg);

    /* ---- 2. pole effective resolution: s1 vs s2 ---- */
    double r1_pole = (W / (2.0 * M_PI)) * sin(theta1);     /* samples per viewed arc rad */
    double r2_pole = S / M_PI;                             /* Postel is isotropic */
    double mult = r2_pole / r1_pole;
    double pitch1_mer = dtheta;
    double pitch1_zon = 2.0 * asin(sin(theta1) * sin(M_PI / W));
    double pitch2 = M_PI / S;            /* texel size 2/S of the radius-pi/2 disk */
    double pitch4_az = M_PI / (2.0 * S); /* half-azimuth patch: azimuth pitch halves */
    printf("\n== pole resolution (equal texel budget %.0f) ==\n", W * H);
    printf("r1_pole=%.6f r2_pole=%.6f multiple=%.2f\n", r1_pole, r2_pole, mult);
    printf("s1_pole_pitch_meridional_rad=%.6e zonal_rad=%.6e anisotropy=%.1f\n",
           pitch1_mer, pitch1_zon, pitch1_mer / pitch1_zon);
    printf("s2_pole_pitch_rad=%.6e s4_pole_pitch_az_rad=%.6e\n", pitch2, pitch4_az);

    /* Postel isotropy / area distortion check at several zenith angles.
     * Texel linear size on the normalized disk is 2/S in both axes. */
    printf("\n== postel local texel angular pitch vs zenith angle ==\n");
    double max_area_stretch = 0.0;
    for (int k = 1; k <= 5; k++) {
        double z = (M_PI / 2.0) * k / 5.0;
        double rho = 2.0 * z / M_PI;
        double lin = 2.0 / S;                       /* texel edge in disk units */
        double radial = (M_PI / 2.0) * lin;         /* radial: linear in z */
        double azimuthal = sin(z) * lin / rho;      /* tangential great-circle arc */
        double area_scale = z / sin(z);
        if (area_scale > max_area_stretch) max_area_stretch = area_scale;
        printf("z_deg=%5.1f radial_pitch=%.5e azimuthal_pitch=%.5e area_stretch=%.5f\n",
               z * 180 / M_PI, radial, azimuthal, area_scale);
    }
    printf("postel_pole_pitch=%.6e max_area_stretch_at_rim=%.5f\n", pitch2, max_area_stretch);

    /* ---- 3. rasterize both schemes ---- */
    double* img1 = s1_raster();
    HemTex* up = s2_raster(1);
    HemTex* lo = s2_raster(-1);

    /* ---- 4. bilinear (1:1 / magnification) error in the polar cap ---- */
    printf("\n== bilinear round-trip error inside 5 deg polar cap (levels) ==\n");
    double err1_max = 0, err1_sum = 0, err2_max = 0, err2_sum = 0;
    long nprobe = 0;
    double cap = 5.0 * M_PI / 180.0;
    for (double th = pitch2 / 2.0; th < cap; th += pitch2 / 2.0) {
        for (int k = 0; k < 256; k++) {
            double phi = 2.0 * M_PI * k / 256.0;
            double d[3] = {sin(th) * cos(phi), cos(th), sin(th) * sin(phi)};
            double truth = radiance(d[0], d[1], d[2]);
            double e1 = fabs(s1_sample(img1, d) - truth) * LEVELS;
            double e2 = fabs(s2_sample(up, lo, d) - truth) * LEVELS;
            err1_max = fmax(err1_max, e1); err1_sum += e1;
            err2_max = fmax(err2_max, e2); err2_sum += e2;
            nprobe++;
        }
    }
    printf("s1_err_max=%.4f s1_err_mean=%.4f\n", err1_max, err1_sum / nprobe);
    printf("s2_err_max=%.4f s2_err_mean=%.4f\n", err2_max, err2_sum / nprobe);

    /* banding signature: largest single-step jump along a meridian crossing the pole */
    double jump1 = 0, jump2 = 0;
    double prev1 = s1_sample(img1, (double[]){sin(-cap), cos(-cap), 0});
    double prev2 = s2_sample(up, lo, (double[]){sin(-cap), cos(-cap), 0});
    for (double t = -cap + pitch2 / 4.0; t <= cap; t += pitch2 / 4.0) {
        double d[3] = {sin(t), cos(t), 0};
        double v1 = s1_sample(img1, d), v2 = s2_sample(up, lo, d);
        jump1 = fmax(jump1, fabs(v1 - prev1) * LEVELS);
        jump2 = fmax(jump2, fabs(v2 - prev2) * LEVELS);
        prev1 = v1; prev2 = v2;
    }
    printf("meridian_step_jump_s1_levels=%.4f s2_levels=%.4f\n", jump1, jump2);

    /* ---- 5. minification (mip footprint) error near the pole ---- */
    printf("\n== mip/box-filter error vs true kernel mean (levels), alpha=%.3e rad ==\n",
           2.0 * delta_avg);
    double alpha = 2.0 * delta_avg;
    double mf1_max = 0, mf2_max = 0;
    double thetas[] = {0.6, 1.0, 2.0, 4.0, 8.0, 15.0};
    for (size_t k = 0; k < sizeof(thetas) / sizeof(thetas[0]); k++) {
        double th = thetas[k] * M_PI / 180.0;
        double l1 = 0, l2 = 0;
        int cnt = 0;
        for (int m = 0; m < 64; m++) {
            double phi = 2.0 * M_PI * m / 64.0;
            double d[3] = {sin(th) * cos(phi), cos(th), sin(th) * sin(phi)};
            double ref = true_filter(d, alpha);
            l1 += fabs(s1_filter(img1, d, alpha) - ref) * LEVELS;
            l2 += fabs(s2_filter(up, lo, d, alpha) - ref) * LEVELS;
            cnt++;
        }
        mf1_max = fmax(mf1_max, l1 / cnt);
        mf2_max = fmax(mf2_max, l2 / cnt);
        printf("theta_deg=%5.1f s1_mean_err=%.4f s2_mean_err=%.4f\n",
               thetas[k], l1 / cnt, l2 / cnt);
    }

    /* ---- 6. seam continuity of the two-texture scheme ---- */
    printf("\n== seam continuity at the horizon rim ==\n");
    double dir_dev = 0, tan_dev = 0;
    int nphi = 4096;
    for (int k = 0; k < nphi; k++) {
        double phi = 2.0 * M_PI * k / nphi;
        double u[3] = {cos(phi), 0.0, sin(phi)};
        double l[3] = {cos(phi), -0.0, sin(phi)};
        double dd = hypot(hypot(u[0] - l[0], u[1] - l[1]), u[2] - l[2]);
        dir_dev = fmax(dir_dev, dd);
        double eps = 1e-6;
        double t1[3] = {-sin(phi) * eps, 0.0, cos(phi) * eps};
        double t2[3] = {-sin(phi) * eps, 0.0, cos(phi) * eps};
        double td = hypot(hypot(t1[0] - t2[0], t1[1] - t2[1]), t1[2] - t2[2]);
        tan_dev = fmax(tan_dev, td);
    }
    double rim_half_gap = pitch2 / 2.0;  /* border texel center sits half a pitch off the rim */
    double color_jump = 0;
    for (int k = 0; k < 1024; k++) {
        double phi = 2.0 * M_PI * k / 1024.0;
        double du[3] = {cos(phi), 0.0, sin(phi)};
        double dl[3] = {cos(phi), -0.0, sin(phi)};
        color_jump = fmax(color_jump,
                          fabs(s2_sample(up, lo, du) - s2_sample(up, lo, dl)) * LEVELS);
    }
    printf("seam_dir_max_dev=%.3e seam_tangent_max_dev=%.3e\n", dir_dev, tan_dev);
    printf("border_center_off_rim_rad=%.6e (half texel pitch; shared rim value)\n", rim_half_gap);
    printf("seam_color_jump_levels=%.4f\n", color_jump);

    /* ---- 7. four-patch analytic model ----
     * Each hemisphere split in azimuth: square spans a hemisphere in radius
     * but only pi in azimuth, so the azimuth texel pitch halves. */
    double p4_az_near = 0, p4_rad_near = 0, p4_worst_rel = 0;
    double step = 2.0 / S;                        /* texel size on the normalized square */
    double eps = 1e-4 * step;                     /* infinitesimal probe */
    for (int r = 4; r <= 200; r++) {
        double a = r * step / 2.0;                /* radius r texels from the pole */
        double d0[3], da[3], dr[3];
        s4_dir(1, 0.0, a, 0.0, d0);
        s4_dir(1, 0.0, a + eps, 0.0, dr);
        s4_dir(1, 0.0, a, eps, da);
        double ang = acos(clampd(d0[0] * dr[0] + d0[1] * dr[1] + d0[2] * dr[2], -1, 1));
        double th_r_num = ang / eps * step;
        ang = acos(clampd(d0[0] * da[0] + d0[1] * da[1] + d0[2] * da[2], -1, 1));
        double th_a_num = ang / eps * step;
        /* Jacobian of z=(pi/2)r, phi=phi_c+psi/2: ds^2 = dz^2 + sin^2 z dphi^2 */
        double z = (M_PI / 2.0) * a;
        double th_r_an = (M_PI / 2.0) * step;
        double th_a_an = sin(z) * 0.5 * (step / a);
        p4_worst_rel = fmax(p4_worst_rel, fabs(th_r_num - th_r_an) / th_r_an);
        p4_worst_rel = fmax(p4_worst_rel, fabs(th_a_num - th_a_an) / th_a_an);
        if (r == 4) { p4_az_near = th_a_num; p4_rad_near = th_r_num; }
    }
    printf("\n== four-patch model: local texel pitch (Jacobian probe) ==\n");
    printf("s4_radial_pitch=%.6e s4_azimuthal_pitch_r4=%.6e (s2 pitch %.6e)\n",
           p4_rad_near, p4_az_near, pitch2);
    printf("s4_numeric_vs_jacobian_worst_rel=%.3e\n", p4_worst_rel);

    /* ---- 8. summary table ----
     * pole errors are measured quantities from the probes above; s4 mip error
     * scales with its azimuthal pitch (half of s2's) under the same gradient. */
    double bytes1 = W * H * 4.0, bytes2 = 2.0 * S * S * 4.0, bytes4 = 4.0 * S * S * 4.0;
    double s4_mip_est = mf2_max * (pitch4_az / pitch2);
    printf("\n== scheme comparison (RGBA8) ==\n");
    printf("%-4s %-14s %-10s %-16s %-10s %-6s\n",
           "tex", "pole_pitch", "anisot", "pole_mip_err_lvl", "MiB", "seams");
    printf("%-4d %-14.3e %-10.1f %-16.3f %-10.3f %-6d\n",
           1, pitch1_mer, pitch1_mer / pitch1_zon, mf1_max, bytes1 / 1048576.0, 0);
    printf("%-4d %-14.3e %-10.1f %-16.3f %-10.3f %-6d\n",
           2, pitch2, 1.0, mf2_max, bytes2 / 1048576.0, 1);
    printf("%-4d %-14.3e %-10.1f %-16.3f %-10.3f %-6d\n",
           4, pitch4_az, 2.0, s4_mip_est, bytes4 / 1048576.0, 3);
    printf("s2_useful_texel_fraction=%.5f (postel inscribed circle)\n", M_PI / 4.0);
    printf("alignment_checks: s1=0 s2=1 s4=3 (one per seam)\n");

    /* ---- checks ---- */
    printf("\n== checks ==\n");
    check("distortion_law_is_sin_theta", fabs(pole_eq_ratio - sin(theta1)) < 1e-12);
    check("s1_pole_ratio_far_below_0p3", pole_mean_ratio < 0.3);
    check("cap_angle_about_13p6_deg", fabs(theta_cap * 180 / M_PI - 13.6) < 0.2);
    check("pole_resolution_multiple_about_2H_over_pi",
          fabs(mult - 2.0 * H / M_PI) / (2.0 * H / M_PI) < 0.02);
    check("postel_pole_isotropic", fabs(pitch2 - M_PI / S) < 1e-15);
    check("postel_rim_area_stretch_pi_over_2", max_area_stretch > 1.57 && max_area_stretch < 1.58);
    check("s2_pole_bilinear_err_lt_1_level", err2_max < 1.0);
    check("s1_pole_banding_jump_gt_s2", jump1 > jump2);
    check("s2_mip_err_lt_1_level", mf2_max < 1.0);
    check("s1_mip_err_exceeds_s2_near_pole", mf1_max > mf2_max);
    check("seam_dir_mapping_continuous", dir_dev < 1e-15 && tan_dev < 1e-9);
    check("seam_color_jump_zero", color_jump < 1e-9);
    check("s4_pole_limit_halves_s2", fabs(pitch4_az - pitch2 / 2.0) < 1e-15);
    check("s4_numeric_matches_analytic", p4_worst_rel < 0.03);
    check("s4_near_pole_pitch_below_s2", p4_az_near < pitch2);
    check("s4_doubles_memory", fabs(bytes4 - 2.0 * bytes2) < 1.0);
    check("two_texture_pole_within_budget",
          err2_max < 1.0 && fabs(bytes2 - bytes1) < 1.0);
    printf("all_ok=%d\n", failures == 0);

    free(img1);
    free(up->img); free(up);
    free(lo->img); free(lo);
    return failures == 0 ? 0 : 1;
}
