
/* albedo: ground albedo bounce on sky radiance, and the per-frame
   gather radius that keeps the estimate exact for a Lambertian plane.

   Model. A Lambertian ground of albedo a is lit by the sky, so its
   radiance is L0 = a * E_sky / pi. That radiance is seen over exactly the
   solid angle the sky itself covers,

       Omega_sky = 2pi (1 - cos theta_v),

   with theta_v the visible angle from the zenith. The energy the ground
   returns to the sky, relative to the unscattered sky, is therefore

       gamma = (a * E_sky/pi) * 2pi (1 - cos theta_v) / E_sky
             = a * V,        V = Omega_sky / 2pi = 1 - cos theta_v.

   gamma is the added fraction; the sky radiance is multiplied by
   1 + gamma. gamma is independent of camera height and viewing direction,
   grows monotonically toward the zenith only because the zenith is the
   last direction the ground fills. It is exactly linear in a, so a table
   over a is exact, not an approximation.

   Radius. For a camera at height h above a flat plane the visible ground
   is a disc. Its angular coverage is closed form:

       F(r) = 1 - h / sqrt(h^2 + r^2),

   so the disc that holds a wanted V is obtained in closed form too:

       theta_max = acos(1 - V),
       r         = h * sqrt(2V - V^2) / (1 - V).     (V = 1 -> infinite)

   Sampling albedo only inside that disc reproduces the full-plane result
   exactly. Snow is dynamic, so the correct per-frame order is: compute V
   from the current sky, solve for r, take the mean albedo over samples
   inside r, then form gamma = mean_a * V. No scene table is stored.
*/
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float r, g, b; } Rgb;

typedef struct { float r, g, b; } RgbAlbedo;

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static int valid_albedo(RgbAlbedo a) {
    return a.r >= 0.0f && a.r <= 1.0f &&
           a.g >= 0.0f && a.g <= 1.0f &&
           a.b >= 0.0f && a.b <= 1.0f;
}

/* sky solid angle above the visible cap, and its fraction of the hemisphere */
static int sky_solid_angle(float cos_theta_v, float* out_omega, float* out_v) {
    if (cos_theta_v < 0.0f || cos_theta_v > 1.0f) return -1;
    if (!out_omega) return -2;
    *out_omega = 2.0f * M_PI * (1.0f - cos_theta_v);
    if (out_v) *out_v = 1.0f - cos_theta_v;
    return 0;
}

/* gamma = a * V, the fraction the ground adds to unscattered sky radiance */
static int ground_gain(RgbAlbedo a, float V, float* out_gamma) {
    if (V < 0.0f || V > 1.0f) return -1;
    if (!valid_albedo(a)) return -2;
    *out_gamma = a.r * V;
    return 0;
}

static int ground_gain_rgb(RgbAlbedo a, float V, Rgb* out_gamma) {
    if (V < 0.0f || V > 1.0f) return -1;
    if (!valid_albedo(a)) return -2;
    out_gamma->r = a.r * V;
    out_gamma->g = a.g * V;
    out_gamma->b = a.b * V;
    return 0;
}

/* solid angle fraction of the hemisphere covered by a ground disc */
static int disc_fraction(float h, float r, float* out_f) {
    if (h <= 0.0f || r < 0.0f) return -1;
    *out_f = 1.0f - h / sqrtf(h * h + r * r);
    return 0;
}

/* disc radius holding sky fraction V for a camera at height h */
static int gather_radius(float V, float h, float* out_radius) {
    if (V < 0.0f || V > 1.0f) return -1;
    if (h <= 0.0f) return -2;
    if (V >= 1.0f) { *out_radius = INFINITY; return 0; }
    *out_radius = h * sqrtf(2.0f * V - V * V) / (1.0f - V);
    return 0;
}

/* gain from a disc of radius r. If r is the radius solved for V this equals
   ground_gain exactly. rc = 1 when that disc cannot hold the requested V. */
static int disc_gain(RgbAlbedo a, float V, float h, float r, float* out_gamma) {
    float f = 0.0f;
    int rc = disc_fraction(h, r, &f);
    if (rc != 0) return rc;
    if (!valid_albedo(a)) return -2;
    *out_gamma = a.r * f;
    if (V < 0.0f || V > 1.0f) return -3;
    return f < V ? 1 : 0;
}

typedef struct {
    float albedo;
    float gain;
} AlbedoNode;

/* per-frame 1-D table over albedo; exact for any a because gain is linear */
#define ALBEDO_TABLE_N 9
typedef struct {
    float V;
    AlbedoNode node[ALBEDO_TABLE_N];
} AlbedoTable;

static void build_table(float V, AlbedoTable* t) {
    t->V = V;
    for (int i = 0; i < ALBEDO_TABLE_N; i++) {
        float a = (float)i / (float)(ALBEDO_TABLE_N - 1);
        t->node[i].albedo = a;
        t->node[i].gain = a * V;
    }
}

static float table_lookup(const AlbedoTable* t, float a) {
    if (a <= 0.0f) return 0.0f;
    if (a >= 1.0f) return t->V;
    int i = 1;
    while (i < ALBEDO_TABLE_N && a > t->node[i].albedo) i++;
    const AlbedoNode* lo = &t->node[i - 1];
    const AlbedoNode* hi = &t->node[i];
    float u = (a - lo->albedo) / (hi->albedo - lo->albedo);
    return lo->gain + u * (hi->gain - lo->gain);
}

/* one pass over triplets (x, z, albedo) inside the disc */
static int disc_albedo_mean(const float* samples, int n, float x0, float z0,
                            float r, float* out_mean) {
    if (n <= 0 || !samples || r < 0.0f) return -1;
    float sum = 0.0f;
    int m = 0;
    for (int i = 0; i < n; i++) {
        const float* s = samples + 3 * i;
        float dx = s[0] - x0, dz = s[1] - z0;
        if (dx * dx + dz * dz <= r * r) { sum += s[2]; m++; }
    }
    if (m == 0) return -2;
    *out_mean = sum / (float)m;
    return 0;
}

/* per-frame estimate: V -> radius -> disc albedo mean -> gamma */
static int frame_gain(float V, float h, float x0, float z0,
                      const float* samples, int n, float* out_gamma) {
    float r = 0.0f, mean = 0.0f;
    int rc;
    if ((rc = gather_radius(V, h, &r)) != 0) return rc;
    if ((rc = disc_albedo_mean(samples, n, x0, z0, r, &mean)) != 0) return rc;
    if (!isfinite(r)) return 2;
    *out_gamma = mean * V;
    return 0;
}

int main(void) {
    float omega = 0.0f, V = 0.0f;
    check("omega_ok", sky_solid_angle(0.0f, &omega, &V) == 0);
    check("full_sky_is_2pi", fabsf(omega - 2.0f * M_PI) < 1e-5f && fabsf(V - 1.0f) < 1e-6f);

    sky_solid_angle(0.5f, &omega, &V);
    check("half_sky_is_pi", fabsf(omega - M_PI) < 1e-5f && fabsf(V - 0.5f) < 1e-6f);
    check("bad_cos", sky_solid_angle(-0.1f, &omega, &V) == -1);
    check("null_omega", sky_solid_angle(0.5f, NULL, &V) == -2);

    float g = 0.0f;
    { RgbAlbedo a = { 0.8f, 0.8f, 0.8f };
      check("gain_full_sky_0p8", ground_gain(a, 1.0f, &g) == 0 && fabsf(g - 0.8f) < 1e-6f);
      check("gain_linear_in_V", ground_gain(a, 0.5f, &g) == 0 && fabsf(g - 0.4f) < 1e-6f); }

    { RgbAlbedo a = { 0.0f, 0.0f, 0.0f }; ground_gain(a, 1.0f, &g);
      check("black_ground_no_gain", fabsf(g) < 1e-6f); }
    { RgbAlbedo a = { 1.0f, 1.0f, 1.0f }; ground_gain(a, 1.0f, &g);
      check("white_ground_doubles", fabsf(g - 1.0f) < 1e-6f); }
    { RgbAlbedo bad = { 1.2f, 0.5f, 0.5f }; check("bad_albedo", ground_gain(bad, 1.0f, &g) == -2); }
    check("bad_V", ground_gain((RgbAlbedo){0.5f,0.5f,0.5f}, 1.5f, &g) == -1);

    { RgbAlbedo a = { 0.9f, 0.6f, 0.3f }; Rgb rgb;
      check("rgb_gain_ok", ground_gain_rgb(a, 0.5f, &rgb) == 0);
      check("rgb_channels_scale", fabsf(rgb.r - 0.45f) < 1e-6f &&
                                  fabsf(rgb.g - 0.30f) < 1e-6f &&
                                  fabsf(rgb.b - 0.15f) < 1e-6f); }

    float h = 1.7f, r = 0.0f, f = 0.0f;
    check("radius_full_is_inf", gather_radius(1.0f, h, &r) == 0 && isinf(r));
    check("radius_zero_at_horizon", gather_radius(0.0f, h, &r) == 0 && fabsf(r) < 1e-6f);
    check("bad_height", gather_radius(0.5f, 0.0f, &r) == -2);
    check("bad_V_radius", gather_radius(-0.1f, h, &r) == -1);

    for (int k = 1; k < 10; k++) {
        float Vk = 0.1f * (float)k;
        gather_radius(Vk, h, &r);
        disc_fraction(h, r, &f);
        char name[64];
        snprintf(name, sizeof name, "radius_recovers_V_%d", k);
        check(name, fabsf(f - Vk) < 1e-5f);
    }

    /* the disc radius reproduces the plane gain exactly */
    { RgbAlbedo a = { 0.8f, 0.8f, 0.8f }; float Vt = 0.85f, gd = 0.0f;
      gather_radius(Vt, h, &r);
      check("disc_exact_0p85", disc_gain(a, Vt, h, r, &gd) == 0 &&
                               fabsf(gd - 0.8f * 0.85f) < 1e-5f);
      check("disc_exact_0p95", gather_radius(0.95f, h, &r) == 0 &&
                               disc_gain(a, 0.95f, h, r, &gd) == 0 &&
                               fabsf(gd - 0.8f * 0.95f) < 1e-5f); }

    /* clipping: a limited radius cannot hold a wanted large V */
    { RgbAlbedo a = { 0.8f, 0.8f, 0.8f }; float gd = 0.0f;
      check("clip_flagged", disc_gain(a, 0.95f, h, 30.0f, &gd) == 1);
      check("clip_gain_below_request", gd < 0.8f * 0.95f);
      disc_fraction(h, 30.0f, &f);
      check("clip_frac_matches", fabsf(gd - 0.8f * f) < 1e-6f); }

    /* per-frame albedo table over a: linear, so exact everywhere */
    AlbedoTable tab;
    build_table(1.0f, &tab);
    check("table_endpoints", fabsf(tab.node[0].gain) < 1e-6f &&
                             fabsf(tab.node[ALBEDO_TABLE_N - 1].gain - 1.0f) < 1e-6f);
    check("table_node_exact", fabsf(table_lookup(&tab, 0.8f) - 0.8f) < 1e-5f);
    { int all_exact = 1;
      for (int i = 0; i <= 100; i++) {
          float a = (float)i / 100.0f;
          if (fabsf(table_lookup(&tab, a) - a * tab.V) > 1e-5f) all_exact = 0;
      }
      check("table_exact_off_nodes", all_exact); }
    { AlbedoTable half; build_table(0.5f, &half);
      check("table_tracks_V", fabsf(table_lookup(&half, 0.8f) - 0.4f) < 1e-6f); }

    /* three albedo tiers, eye height, V = 0.85 (theta_v ~ 60 deg) */
    { float Vt = 0.85f, gd = 0.0f;
      gather_radius(Vt, h, &r);
      RgbAlbedo fresh = { 0.85f, 0.85f, 0.85f };
      RgbAlbedo old   = { 0.70f, 0.70f, 0.70f };
      RgbAlbedo slush = { 0.50f, 0.50f, 0.50f };
      disc_gain(fresh, Vt, h, r, &gd);
      check("tier_fresh_snow",  fabsf(gd - 0.7225f) < 1e-4f);
      disc_gain(old, Vt, h, r, &gd);
      check("tier_old_snow",    fabsf(gd - 0.5950f) < 1e-4f);
      disc_gain(slush, Vt, h, r, &gd);
      check("tier_slush",       fabsf(gd - 0.4250f) < 1e-4f); }

    /* one-pass disc albedo mean over a small grid of (x, z, albedo) */
    { float s[3 * 7] = { 0,0,0.8f, 1,0,0.8f, 2,0,0.8f, 3,0,0.6f,
                         50,50,0.2f, 51,50,0.2f, 52,50,0.2f };
      float mean = 0.0f;
      gather_radius(0.7f, h, &r);   /* r ~ 5.41 m: all four inner samples */
      check("disc_mean_ok", disc_albedo_mean(s, 7, 0.0f, 0.0f, r, &mean) == 0);
      check("disc_mean_value", fabsf(mean - 0.75f) < 1e-6f);
      check("disc_mean_empty", disc_albedo_mean(s, 7, 1000.0f, 0.0f, r, &mean) == -2);
      check("disc_mean_bad_input", disc_albedo_mean(NULL, 7, 0.0f, 0.0f, r, &mean) == -1); }

    /* end to end per-frame path: V -> r -> mean albedo -> gamma */
    { float s[3 * 4] = { 0,0,0.85f, 2,0,0.85f, 4,0,0.55f, 60,60,0.10f };
      float gam = 0.0f;
      check("frame_gain_ok", frame_gain(0.5f, h, 0.0f, 0.0f, s, 4, &gam) == 0);
      /* r(V=0.5) ~ 2.94 m -> samples at 0 and 2 m: mean 0.85, 4 m is out */
      check("frame_gain_value", fabsf(gam - 0.85f * 0.5f) < 1e-5f); }

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
