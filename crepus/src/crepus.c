
/* crepus: when crepuscular shafts are visible, and which renderer to use.

   Setup: a horizontal cloud deck at height h with a slit. The slit is a thin
   long opening; the sun behind it lights a slab of air. The slab is the slit
   (width w across, length along the slit) swept along the light direction d.
   The eye sees a streak only when it looks nearly along the slab's face, i.e.
   nearly parallel to the slit's long axis, because that is the only angle at
   which the slab's large lateral extent is foreshortened away and the eye
   stays inside the lit air for a long run.

   Conventions follow sun/: y up, azimuth from +x toward +z, sun_dir points
   toward the sun; light travels along -sun_dir. */
#define _POSIX_C_SOURCE 199309L

#include <stdio.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float x, y, z; } V3;

static V3 v3(float x, float y, float z) { V3 v = {x, y, z}; return v; }
static float dot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static V3 cross(V3 a, V3 b) {
    return v3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
static float len(V3 a) { return sqrtf(dot(a, a)); }
static V3 unit(V3 a) {
    float l = len(a);
    return l > 1e-12f ? v3(a.x/l, a.y/l, a.z/l) : v3(0.0f, 0.0f, 0.0f);
}
static float deg2rad(float d) { return d * M_PI / 180.0f; }
static float rad2deg(float r) { return r * 180.0f / M_PI; }
static float clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

/* ------------------------------------------------------------------ */
/* geometry                                                            */
/* ------------------------------------------------------------------ */

/* unit vector toward the sun */
static int sun_dir(float elev_deg, float az_deg, V3* out) {
    if (elev_deg < -90.0f || elev_deg > 90.0f) return -1;
    float e = deg2rad(elev_deg), a = deg2rad(az_deg);
    *out = v3(cosf(e)*cosf(a), sinf(e), cosf(e)*sinf(a));
    return 0;
}

/* horizontal unit vector along the slit's long axis, at a compass bearing */
static V3 slit_dir(float bearing_deg) {
    float b = deg2rad(bearing_deg);
    return v3(cosf(b), 0.0f, sinf(b));
}

/* the lit slab is a sheet spanned by the slit axis and the light direction.
   its normal is fixed by both: this is why visibility depends on slit
   pointing and sun azimuth together, not on either alone. */
static int sheet_normal(V3 slit, V3 light_dir, V3* out) {
    V3 n = cross(slit, light_dir);
    if (len(n) < 1e-9f) return -1;   /* slit parallel to the rays: sheet undefined */
    *out = unit(n);
    return 0;
}

/* psi: angle between the sight line and the sheet plane.
   sin(psi) = |v . N|; psi = 0 means looking along the sheet, edge-on. */
static int view_angle_to_sheet(V3 view, V3 slit, V3 light_dir, float* psi_rad) {
    V3 n;
    if (sheet_normal(slit, light_dir, &n) != 0) return -1;
    *psi_rad = asinf(clampf(fabsf(dot(unit(view), n)), 0.0f, 1.0f));
    return 0;
}

/* flat-deck closed form for a horizontal sight line at azimuth phi.
   with delta = slit bearing - sun azimuth, e = sun elevation:
     sin(psi) = sin(e) * |sin(phi - delta_slit)| / sqrt(sin^2 e + cos^2 e sin^2 delta)
   when the slit is aligned with the sun (delta = 0) this collapses to
   psi = |phi - slit_bearing|: the angle between sight line and slit. */
static int psi_closed_form(float sun_elev_deg, float slit_bearing_deg,
                           float sun_az_deg, float view_az_deg, float* psi_rad) {
    float e = deg2rad(sun_elev_deg);
    float d = deg2rad(slit_bearing_deg - sun_az_deg);
    float se = sinf(e), ce = cosf(e);
    float den = sqrtf(se*se + ce*ce*sinf(d)*sinf(d));
    if (den < 1e-9f) return -1;
    float s = se * fabsf(sinf(deg2rad(view_az_deg - slit_bearing_deg))) / den;
    *psi_rad = asinf(clampf(s, 0.0f, 1.0f));
    return 0;
}

/* slant length of the shaft from cloud base to the ground along the rays */
static float shaft_length(float cloud_h, float sun_elev_deg) {
    float s = sinf(deg2rad(sun_elev_deg));
    if (s < 0.01f) s = 0.01f;
    return cloud_h / s;
}

/* threshold: the eye ray must stay inside the lit slab (width w) for the
   shaft's full run lambda, i.e. w / sin(psi) >= lambda. relaxing the required
   fraction K multiplies the threshold by K. */
static float psi_max(float slit_w, float shaft_len) {
    if (shaft_len <= 0.0f) return 0.0f;
    return asinf(clampf(slit_w / shaft_len, 0.0f, 1.0f));
}

/* ------------------------------------------------------------------ */
/* trigger                                                             */
/* ------------------------------------------------------------------ */

/* fraction of the solar disk hidden by a deck of optical depth tau at
   zenith angle z, times the areal cover. */
static float sun_obscuration(float tau, float cover, float sun_elev_deg) {
    float mu = cosf(deg2rad(90.0f - sun_elev_deg));
    if (mu < 0.02f) mu = 0.02f;
    float opaque = 1.0f - expf(-tau / mu);
    return clampf(cover, 0.0f, 1.0f) * opaque;
}

/* the three ranges that together gate shaft rendering */
#define OBSC_MIN   0.90f   /* sun disk must be hidden */
#define SLIT_W_MIN 50.0f   /* narrower: diffraction dominates, see classify */
#define SLIT_W_MAX 2000.0f /* wider: no shaft edges, just open sky */
#define ELEV_MIN   2.0f
#define ELEV_MAX   45.0f

typedef struct {
    float sun_obsc;     /* 0..1, fraction of solar disk blocked */
    float slit_w;       /* metres, slit width across the shaft */
    float psi_deg;      /* view angle off the sheet plane */
} TriggerIn;

typedef struct {
    int on;             /* render shafts this frame */
    float psi_max_deg;  /* threshold the view angle was tested against */
    const char* why;    /* first failing gate, or "ok" */
} TriggerOut;

static TriggerOut trigger_shafts(const TriggerIn* in, float cloud_h, float sun_elev_deg) {
    TriggerOut o = {0, 0.0f, "ok"};
    float lam = shaft_length(cloud_h, sun_elev_deg);
    o.psi_max_deg = rad2deg(psi_max(in->slit_w, lam));

    if (sun_elev_deg < ELEV_MIN || sun_elev_deg > ELEV_MAX) { o.why = "sun_elev"; return o; }
    if (in->sun_obsc < OBSC_MIN)                            { o.why = "sun_visible"; return o; }
    if (in->slit_w < SLIT_W_MIN || in->slit_w > SLIT_W_MAX) { o.why = "slit_width"; return o; }
    if (in->psi_deg >= o.psi_max_deg)                       { o.why = "view_angle"; return o; }

    o.on = 1;
    return o;
}

/* ------------------------------------------------------------------ */
/* renderer choice                                                     */
/* ------------------------------------------------------------------ */

typedef enum { IMPL_SCREEN_RAYS, IMPL_CUBEMAP_NOISE } Impl;

/* screen-space rays are rebuilt from the camera each frame: cheap, no bake,
   but the streak field is anchored to the frame and swims when the head
   turns. a cubemap bake is anchored to world directions: it holds still
   under rotation and costs a rebake whenever the sun or deck moves.
   choice is driven by the one question that actually separates them:
   may the shafts move with the camera? */
static Impl choose_impl(int may_follow_camera) {
    return may_follow_camera ? IMPL_SCREEN_RAYS : IMPL_CUBEMAP_NOISE;
}

/* ------------------------------------------------------------------ */
/* discriminator: shafts vs cloud-gap diffraction                      */
/* ------------------------------------------------------------------ */

/* rays are set by the slit's shadow projection: all edges share one
   vanishing point on the solar/antisolar axis, they are neutral (no fringe
   order), they run to the horizon, and they are world-anchored. gap
   diffraction is set by the cloud edge: fringes stack with a hue sequence,
   stay within a few cloud widths of the edge, and have no common vanishing
   point. mixing the two into one parameter set breaks under rotation,
   because only one of them is world-anchored. */
typedef struct {
    float vp_err_deg;     /* ray-edge convergence vs projected sun axis */
    float hue_step_deg;   /* hue change per fringe across the boundary */
    float extent_ratio;   /* streak length / generating cloud element width */
    float anchor_err_deg; /* pattern drift per degree of head turn */
} Evidence;

typedef enum { PHENOM_CREPUSCULAR, PHENOM_EDGE_DIFFRACTION, PHENOM_AMBIGUOUS } Phenomenon;

static Phenomenon classify(const Evidence* e, const char** why) {
    int c = (e->vp_err_deg < 3.0f) + (e->hue_step_deg < 2.0f) +
            (e->extent_ratio > 5.0f) + (e->anchor_err_deg < 0.5f);
    int d = (e->hue_step_deg > 8.0f) + (e->extent_ratio < 3.0f) +
            (e->vp_err_deg > 8.0f);

    if (c >= 3 && d <= 1) { *why = "shared_vp,hue_flat,long,anchored"; return PHENOM_CREPUSCULAR; }
    if (d >= 2 && c <= 2) { *why = "fringe_order,local,no_vp";        return PHENOM_EDGE_DIFFRACTION; }
    *why = "evidence_conflicts";
    return PHENOM_AMBIGUOUS;
}

/* ------------------------------------------------------------------ */
/* cost                                                                */
/* ------------------------------------------------------------------ */

static unsigned hash3(int x, int y, int z) {
    unsigned h = (unsigned)(x * 374761393) ^ (unsigned)(y * 668265263)
               ^ (unsigned)(z * 2147483647);
    h = (h ^ (h >> 13)) * 1274126177u;
    return h ^ (h >> 16);
}

/* trilinear value noise: 8 hashes per sample */
static float vnoise3(float x, float y, float z) {
    int xi = (int)floorf(x), yi = (int)floorf(y), zi = (int)floorf(z);
    float fx = x - xi, fy = y - yi, fz = z - zi;
    fx = fx*fx*(3.0f - 2.0f*fx);
    fy = fy*fy*(3.0f - 2.0f*fy);
    fz = fz*fz*(3.0f - 2.0f*fz);
    float c[8];
    for (int i = 0; i < 8; i++)
        c[i] = (hash3(xi + (i & 1), yi + ((i >> 1) & 1), zi + ((i >> 2) & 1)) & 0xffff)
               / 65535.0f;
    float x00 = c[0] + (c[1]-c[0])*fx, x10 = c[2] + (c[3]-c[2])*fx;
    float x01 = c[4] + (c[5]-c[4])*fx, x11 = c[6] + (c[7]-c[6])*fx;
    float y0 = x00 + (x10-x00)*fy, y1 = x01 + (x11-x01)*fy;
    return y0 + (y1-y0)*fz;
}

static float fbm3(float x, float y, float z, int oct) {
    float a = 0.5f, s = 0.0f;
    for (int i = 0; i < oct; i++) {
        s += a * vnoise3(x, y, z);
        x *= 2.03f; y *= 2.03f; z *= 2.03f; a *= 0.5f;
    }
    return s;
}

static volatile float sink;

/* screen-space shafts: quarter-res buffer, N radial taps from the sun's
   screen position, each tap a bilinear fetch plus a depth mask. one pass,
   every frame, anchored to the frame. */
static float bilin(float x, float y) {
    int ix = (int)floorf(x), iy = (int)floorf(y);
    float ax = x - ix, ay = y - iy;
    float a = (hash3(ix, iy, 0) & 0xffff) / 65535.0f;
    float b = (hash3(ix+1, iy, 0) & 0xffff) / 65535.0f;
    float c = (hash3(ix, iy+1, 0) & 0xffff) / 65535.0f;
    float d = (hash3(ix+1, iy+1, 0) & 0xffff) / 65535.0f;
    float top = a + (b - a) * ax, bot = c + (d - c) * ax;
    return top + (bot - top) * ay;
}

static double screen_rays_pass(int taps) {
    const int w = 480, h = 270;          /* quarter res of 1080p */
    const float sx = 120.0f, sy = 90.0f; /* sun's screen position */
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    float acc = 0.0f;
    for (int y = 0; y < h; y++) {
        for (int x = 0; x < w; x++) {
            float s = 0.0f, wsum = 0.0f;
            for (int k = 0; k < taps; k++) {
                float t = (float)(k + 1) / (float)taps;
                float px = x + (sx - x) * t;
                float py = y + (sy - y) * t;
                float mask = 1.0f / (1.0f + t * t);   /* sky-vs-geometry weight */
                s += bilin(px * 0.25f, py * 0.25f) * mask;
                wsum += mask;
            }
            acc += s / wsum;
        }
    }
    sink = acc;
    clock_gettime(CLOCK_MONOTONIC, &t1);
    return (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
}

/* cubemap bake: 6 faces at res^2, four octaves per texel. one shot, and
   again whenever the sun or the deck moves. */
static double cubemap_bake(int res) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    float acc = 0.0f;
    for (int f = 0; f < 6; f++)
        for (int y = 0; y < res; y++)
            for (int x = 0; x < res; x++)
                acc += fbm3(x * 0.03f, y * 0.03f, f * 1.7f, 4);
    sink = acc;
    clock_gettime(CLOCK_MONOTONIC, &t1);
    return (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
}

/* per-frame sky lookup from the baked cube: one bilinear fetch per pixel. */
static double cubemap_lookup(int w, int h) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    float acc = 0.0f;
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++)
            acc += bilin((float)x * 0.7f, (float)y * 0.7f);
    sink = acc;
    clock_gettime(CLOCK_MONOTONIC, &t1);
    return (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
}

/* ------------------------------------------------------------------ */
/* tests                                                               */
/* ------------------------------------------------------------------ */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static int near(float a, float b, float tol) { return fabsf(a - b) <= tol; }

int main(int argc, char** argv) {
    int bench = (argc > 1 && strcmp(argv[1], "--bench") == 0);

    /* sun at 20 deg elevation, azimuth 180 (south); rays run north. */
    V3 sun, sheet;
    sun_dir(20.0f, 180.0f, &sun);
    V3 light = v3(-sun.x, -sun.y, -sun.z);          /* direction light travels */
    V3 slit = slit_dir(180.0f);                      /* slit along the sun's azimuth */

    check("sheet_normal_ok", sheet_normal(slit, light, &sheet) == 0);
    check("sheet_perp_slit", fabsf(dot(sheet, slit)) < 1e-5f);
    check("sheet_perp_light", fabsf(dot(sheet, light)) < 1e-5f);

    /* looking at the sun: sight line is along -light, always edge-on */
    float psi = 1.0f;
    check("toward_sun_edge_on", view_angle_to_sheet(sun, slit, light, &psi) == 0);
    check("toward_sun_psi_zero", psi < 1e-4f);

    /* horizontal sight line along the slit: edge-on; at 90 deg to it: broad */
    V3 view_along = slit_dir(180.0f), view_across = slit_dir(90.0f);
    float psi_along = 1.0f, psi_across = 1.0f;
    view_angle_to_sheet(view_along, slit, light, &psi_along);
    view_angle_to_sheet(view_across, slit, light, &psi_across);
    check("along_slit_edge_on", rad2deg(psi_along) < 0.1f);
    check("across_slit_broad", rad2deg(psi_across) > 10.0f);

    /* closed form agrees with the vector form for a horizontal sight line */
    float cf = 1.0f;
    psi_closed_form(20.0f, 180.0f, 180.0f, 190.0f, &cf);
    float vf = 1.0f;
    V3 view190 = slit_dir(190.0f);
    view_angle_to_sheet(view190, slit, light, &vf);
    check("closed_form_matches", near(rad2deg(cf), rad2deg(vf), 0.01f));
    /* aligned slit: psi collapses to the azimuth offset from the slit */
    check("aligned_slit_is_azimuth_gap", near(rad2deg(cf), 10.0f, 0.05f));

    /* misaligned slit punishes a horizontal look at the same offset */
    float mis = 1.0f;
    psi_closed_form(20.0f, 220.0f, 180.0f, 190.0f, &mis);
    check("misaligned_slit_larger", mis > cf);

    /* threshold grows with slit width, shrinks with shaft length */
    float lam = shaft_length(2000.0f, 20.0f);
    check("shaft_len_positive", lam > 5000.0f && lam < 6000.0f);
    float t200 = rad2deg(psi_max(200.0f, lam));
    float t500 = rad2deg(psi_max(500.0f, lam));
    float t1000 = rad2deg(psi_max(1000.0f, lam));
    check("threshold_monotone_width", t200 < t500 && t500 < t1000);
    check("threshold_t200_near_2", near(t200, 1.96f, 0.1f));
    check("threshold_t1000_near_10", near(t1000, 9.83f, 0.1f));
    float t_low = rad2deg(psi_max(500.0f, shaft_length(2000.0f, 10.0f)));
    check("low_sun_shrinks_threshold", t_low < t500);

    /* trigger gates */
    TriggerIn ok = {0.95f, 500.0f, 3.0f};
    TriggerOut o = trigger_shafts(&ok, 2000.0f, 20.0f);
    check("trigger_on", o.on && strcmp(o.why, "ok") == 0);

    TriggerIn vis = ok; vis.sun_obsc = 0.5f;
    o = trigger_shafts(&vis, 2000.0f, 20.0f);
    check("trigger_off_sun_visible", !o.on && strcmp(o.why, "sun_visible") == 0);

    TriggerIn narrow = ok; narrow.slit_w = 20.0f;
    o = trigger_shafts(&narrow, 2000.0f, 20.0f);
    check("trigger_off_narrow", !o.on && strcmp(o.why, "slit_width") == 0);

    TriggerIn wide = ok; wide.slit_w = 5000.0f;
    o = trigger_shafts(&wide, 2000.0f, 20.0f);
    check("trigger_off_wide", !o.on && strcmp(o.why, "slit_width") == 0);

    TriggerIn turned = ok; turned.psi_deg = 30.0f;
    o = trigger_shafts(&turned, 2000.0f, 20.0f);
    check("trigger_off_view_angle", !o.on && strcmp(o.why, "view_angle") == 0);

    TriggerIn low = ok;
    o = trigger_shafts(&low, 2000.0f, 1.0f);
    check("trigger_off_low_sun", !o.on && strcmp(o.why, "sun_elev") == 0);

    /* obscuration model: thicker deck blocks more */
    check("obsc_thick_deck", sun_obscuration(20.0f, 0.9f, 20.0f) > 0.85f);
    check("obsc_thin_deck", sun_obscuration(0.2f, 0.9f, 20.0f) < 0.5f);

    /* renderer choice is driven by whether shafts may follow the camera */
    check("impl_screen_when_allowed", choose_impl(1) == IMPL_SCREEN_RAYS);
    check("impl_cubemap_when_stable", choose_impl(0) == IMPL_CUBEMAP_NOISE);

    /* discriminator */
    const char* why = "";
    Evidence shaft_ev = {1.5f, 0.5f, 12.0f, 0.1f};
    Evidence diff_ev  = {25.0f, 14.0f, 1.5f, 0.1f};
    check("classify_shaft", classify(&shaft_ev, &why) == PHENOM_CREPUSCULAR);
    check("classify_diffraction", classify(&diff_ev, &why) == PHENOM_EDGE_DIFFRACTION);
    Evidence mixed = {10.0f, 5.0f, 4.0f, 3.0f};
    check("classify_mixed_ambiguous", classify(&mixed, &why) == PHENOM_AMBIGUOUS);

    /* three-tier table, printed whether or not we time anything.
       cloud base 2 km, sun 20 deg: shaft run lambda = 5.85 km. */
    printf("cloud_h_m=2000,sun_elev_deg=20,shaft_len_km=%.2f\n", lam / 1000.0f);
    printf("slit_w_m=%g,%g,%g\n", 200.0f, 500.0f, 1000.0f);
    printf("psi_max_deg=%.2f,%.2f,%.2f\n", t200, t500, t1000);

    if (bench) {
        double rays = screen_rays_pass(24);   /* quarter-res, 24 taps */
        double bake = cubemap_bake(128);
        double bake_1024 = bake * (1024.0 * 1024.0) / (128.0 * 128.0);
        double look = cubemap_lookup(1920, 1080);
        printf("screen_rays_quarter_res_ms=%.3f\n", rays * 1e3);
        printf("cubemap_bake_1024_ms=%.1f\n", bake_1024 * 1e3);
        printf("cubemap_lookup_1080p_ms=%.3f\n", look * 1e3);
        printf("note=single_core,memory_sim;gpu_parallelises_the_same_work\n");
    }

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
