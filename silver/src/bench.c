
/* bench: limb intersection for the silver-lining pass.
 *
 * precise: layered sampling — fixed-step march through the density field,
 *          then bisection on the density = 0.5 crossing (the limb point)
 * fast:    analytic ray vs the cloud's bounding sphere
 *
 * Reports ns/ray for both, extrapolated frame costs, and the screen-space
 * offset between the two limb positions for a typical lumpy cloud.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double x, y, z; } V3;
static V3 v3(double x, double y, double z) { V3 v = { x, y, z }; return v; }
static V3 vadd(V3 a, V3 b) { return v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static V3 vsub(V3 a, V3 b) { return v3(a.x - b.x, a.y - b.y, a.z - b.z); }
static V3 vscale(V3 a, double s) { return v3(a.x * s, a.y * s, a.z * s); }
static double vdot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static double vlen(V3 a) { return sqrt(vdot(a, a)); }

/* screen: 1920x1080, 60 deg vertical fov; camera at origin, cloud on +z */
#define SCR_W 1920
#define SCR_H 1080
#define TAN_HALF 0.5773502691896258
#define RAD_PER_PX (M_PI / 180.0 * 60.0 / 1080.0)
#define CLOUD_D 1500.0

#define NSPH 8
static V3 sc[NSPH];
static double sr[NSPH];
static V3 bound_c;
static double bound_r;
static int nsph_active = NSPH;

static uint64_t rs = 0x9E3779B97F4A7C15ull;
static uint64_t xnext(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double frand(void) { return (xnext() >> 11) * (1.0 / 9007199254740992.0); }

/* typical cloud: lumpy union of 8 spheres, slightly flattened */
static void make_cloud(void) {
    int i;
    bound_c = v3(0, 0, CLOUD_D);
    for (i = 0; i < NSPH; i++) {
        double th = frand() * 2.0 * M_PI;
        double ph = acos(2.0 * frand() - 1.0);
        double rr = 30.0 * cbrt(frand());
        sc[i] = v3(bound_c.x + rr * sin(ph) * cos(th),
                   bound_c.y + rr * sin(ph) * sin(th) * 0.6,
                   bound_c.z + rr * cos(ph) * 0.6);
        sr[i] = 8.0 + 12.0 * frand();
    }
    bound_r = 0.0;
    for (i = 0; i < NSPH; i++) {
        double d = vlen(vsub(sc[i], bound_c)) + sr[i];
        if (d > bound_r) bound_r = d;
    }
}

static double density(V3 p) {
    double d = 0.0;
    int i;
    for (i = 0; i < nsph_active; i++) {
        V3 q = vsub(p, sc[i]);
        double u = 1.0 - vdot(q, q) / (sr[i] * sr[i]);
        if (u > 0.0) d += u;
    }
    return d;
}

static int bound_slab(V3 ro, V3 rd, double* t0, double* t1) {
    V3 oc = vsub(ro, bound_c);
    double b = vdot(oc, rd);
    double c = vdot(oc, oc) - bound_r * bound_r;
    double disc = b * b - c;
    if (disc < 0.0) return 0;
    double s = sqrt(disc);
    *t0 = -b - s;
    *t1 = -b + s;
    return *t1 > 0.0;
}

#define MARCH_STEPS 128
static int edge_precise(V3 ro, V3 rd, V3* out) {
    double t0, t1, dt, tp, t;
    int i, k;
    if (!bound_slab(ro, rd, &t0, &t1)) return 0;
    dt = (t1 - t0) / MARCH_STEPS;
    tp = t0;
    for (i = 1; i <= MARCH_STEPS; i++) {
        t = t0 + i * dt;
        if (density(vadd(ro, vscale(rd, t))) >= 0.5) {
            double a = tp, b = t;
            for (k = 0; k < 24; k++) {
                double m = 0.5 * (a + b);
                if (density(vadd(ro, vscale(rd, m))) >= 0.5) b = m; else a = m;
            }
            *out = vadd(ro, vscale(rd, 0.5 * (a + b)));
            return 1;
        }
        tp = t;
    }
    return 0;
}

static int edge_fast(V3 ro, V3 rd, V3* out) {
    double t0, t1;
    if (!bound_slab(ro, rd, &t0, &t1)) return 0;
    *out = vadd(ro, vscale(rd, t0 > 0.0 ? t0 : t1));
    return 1;
}

static V3 pixel_ray(int px, int py) {
    double x = (px + 0.5 - SCR_W / 2.0) / (SCR_H / 2.0) * TAN_HALF;
    double y = -(py + 0.5 - SCR_H / 2.0) / (SCR_H / 2.0) * TAN_HALF;
    V3 d = v3(x, y, 1.0);
    return vscale(d, 1.0 / vlen(d));
}

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static volatile double sink;

int main(void) {
    int failures = 0;
    make_cloud();
    V3 ro = v3(0, 0, 0);

    /* validate precise against an analytic single-sphere edge */
    nsph_active = 1;
    sc[0] = v3(0, 0, CLOUD_D);
    sr[0] = 40.0;
    bound_r = 40.0;
    V3 p;
    double expect = CLOUD_D - 40.0 / sqrt(2.0); /* density 0.5 at d = r/sqrt(2) */
    int hit = edge_precise(ro, v3(0, 0, 1), &p);
    double verr = fabs(p.z - expect);
    printf("validate_precise_hit=%d\n", hit);
    printf("validate_single_sphere_err_m=%.6f\n", verr);
    if (!hit || verr > 0.01) failures++;
    nsph_active = NSPH;
    make_cloud();

    /* limb offsets: per screen row, first-hit column of each method */
    double sum = 0.0, mx = 0.0;
    int n = 0, py, px;
    int half = (int)(bound_r / CLOUD_D / RAD_PER_PX) + 40;
    for (py = SCR_H / 2 - half; py <= SCR_H / 2 + half; py += 2) {
        int lp = -1, lf = -1, rp = -1, rf = -1;
        for (px = SCR_W / 2 - 2 * half; px < SCR_W / 2; px++) {
            if (edge_precise(ro, pixel_ray(px, py), &p)) { lp = px; break; }
        }
        for (px = SCR_W / 2 - 2 * half; px < SCR_W / 2; px++) {
            if (edge_fast(ro, pixel_ray(px, py), &p)) { lf = px; break; }
        }
        for (px = SCR_W / 2 + 2 * half; px > SCR_W / 2; px--) {
            if (edge_precise(ro, pixel_ray(px, py), &p)) { rp = px; break; }
        }
        for (px = SCR_W / 2 + 2 * half; px > SCR_W / 2; px--) {
            if (edge_fast(ro, pixel_ray(px, py), &p)) { rf = px; break; }
        }
        if (lp >= 0 && lf >= 0) { double d = abs(lp - lf); sum += d; n++; if (d > mx) mx = d; }
        if (rp >= 0 && rf >= 0) { double d = abs(rp - rf); sum += d; n++; if (d > mx) mx = d; }
    }
    printf("offset_mean_px=%.2f\n", n ? sum / n : 0.0);
    printf("offset_max_px=%.0f\n", mx);

    /* timing: (a) mixed rays over the cloud box (most miss the slab, the
     * realistic full-screen case), (b) rays into the cloud disk (all hit
     * the slab, the worst case that limb pixels actually pay) */
    int N = 100000, i;
    double t0, t1, ns_precise, ns_fast, ns_precise_hit, ns_fast_hit;
    int cdisk = (int)(bound_r / CLOUD_D / RAD_PER_PX);
    for (i = 0; i < 2; i++) { /* warmup + measure */
        t0 = now_s();
        for (i = 0; i < N; i++) {
            int px2 = SCR_W / 2 - half + (int)(frand() * 2 * half);
            int py2 = SCR_H / 2 - half + (int)(frand() * 2 * half);
            if (edge_precise(ro, pixel_ray(px2, py2), &p)) sink += p.x;
        }
        t1 = now_s();
    }
    ns_precise = (t1 - t0) / N * 1e9;
    for (i = 0; i < 2; i++) {
        t0 = now_s();
        for (i = 0; i < N; i++) {
            int px2 = SCR_W / 2 - half + (int)(frand() * 2 * half);
            int py2 = SCR_H / 2 - half + (int)(frand() * 2 * half);
            if (edge_fast(ro, pixel_ray(px2, py2), &p)) sink += p.x;
        }
        t1 = now_s();
    }
    ns_fast = (t1 - t0) / N * 1e9;
    for (i = 0; i < 2; i++) {
        t0 = now_s();
        for (i = 0; i < N; i++) {
            int px2 = SCR_W / 2 - cdisk + (int)(frand() * 2 * cdisk);
            int py2 = SCR_H / 2 - cdisk + (int)(frand() * 2 * cdisk);
            if (edge_precise(ro, pixel_ray(px2, py2), &p)) sink += p.x;
        }
        t1 = now_s();
    }
    ns_precise_hit = (t1 - t0) / N * 1e9;
    for (i = 0; i < 2; i++) {
        t0 = now_s();
        for (i = 0; i < N; i++) {
            int px2 = SCR_W / 2 - cdisk + (int)(frand() * 2 * cdisk);
            int py2 = SCR_H / 2 - cdisk + (int)(frand() * 2 * cdisk);
            if (edge_fast(ro, pixel_ray(px2, py2), &p)) sink += p.x;
        }
        t1 = now_s();
    }
    ns_fast_hit = (t1 - t0) / N * 1e9;

    double full_px = (double)SCR_W * SCR_H;
    double limb_px = 2.0 * M_PI * (bound_r / CLOUD_D / RAD_PER_PX); /* one cloud perimeter */
    printf("cloud_bound_r_m=%.1f\n", bound_r);
    printf("cloud_limb_px=%.0f\n", limb_px);
    printf("precise_ns_per_ray=%.0f\n", ns_precise);
    printf("fast_ns_per_ray=%.1f\n", ns_fast);
    printf("precise_ns_per_hit_ray=%.0f\n", ns_precise_hit);
    printf("fast_ns_per_hit_ray=%.1f\n", ns_fast_hit);
    printf("cost_ratio_hit=%.0f\n", ns_precise_hit / ns_fast_hit);
    printf("precise_fullframe_ms=%.1f\n", ns_precise * full_px / 1e6);
    printf("fast_fullframe_ms=%.1f\n", ns_fast * full_px / 1e6);
    printf("precise_limb_1cloud_ms=%.3f\n", ns_precise_hit * limb_px / 1e6);
    printf("precise_limb_50clouds_ms=%.2f\n", ns_precise_hit * limb_px * 50.0 / 1e6);
    printf("fast_limb_50clouds_ms=%.3f\n", ns_fast_hit * limb_px * 50.0 / 1e6);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
