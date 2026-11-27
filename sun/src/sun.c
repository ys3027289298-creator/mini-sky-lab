
/* sun: direction from elevation and azimuth, plus shadow-relevant angles. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float x, y, z; } V3;

static float deg2rad(float d) { return d * M_PI / 180.0f; }

/* y is up; azimuth measured from +x toward +z */
static int sun_dir(float elevation_deg, float azimuth_deg, V3* out) {
    if (elevation_deg < -90.0f || elevation_deg > 90.0f) return -1;
    float e = deg2rad(elevation_deg);
    float a = deg2rad(azimuth_deg);
    out->x = cosf(e) * cosf(a);
    out->y = sinf(e);
    out->z = cosf(e) * sinf(a);
    return 0;
}

/* air mass: relative path length through atmosphere, Kasten-Young form */
static int air_mass(float elevation_deg, float* out) {
    if (elevation_deg <= -90.0f || elevation_deg > 90.0f) return -1;
    float e = elevation_deg;
    if (e < 0.0f) e = 0.0f;
    /* Kasten-Young takes the zenith angle, not the elevation */
    float z = 90.0f - e;
    float denom = cosf(deg2rad(z)) + 0.50572f * powf(96.07995f - z, -1.6364f);
    if (denom < 1e-6f) return -2;
    *out = 1.0f / denom;
    return 0;
}

/* transmittance through the atmosphere for a given air mass */
static float transmittance(float air_mass_val, float extinction) {
    if (air_mass_val < 0.0f || extinction < 0.0f) return -1.0f;
    return expf(-extinction * air_mass_val);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    V3 d;
    check("sun_up_ok", sun_dir(90.0f, 0.0f, &d) == 0);
    check("zenith_is_up", fabsf(d.y - 1.0f) < 1e-5f);
    check("zenith_no_horizontal", fabsf(d.x) < 1e-5f && fabsf(d.z) < 1e-5f);

    sun_dir(0.0f, 0.0f, &d);
    check("horizon_is_flat", fabsf(d.y) < 1e-6f);
    check("horizon_points_x", fabsf(d.x - 1.0f) < 1e-5f);

    sun_dir(45.0f, 90.0f, &d);
    check("azimuth_90_is_z", fabsf(d.z - cosf(deg2rad(45.0f))) < 1e-5f);

    check("sun_unit_length",
          fabsf(sqrtf(d.x*d.x + d.y*d.y + d.z*d.z) - 1.0f) < 1e-5f);

    check("bad_elevation", sun_dir(120.0f, 0.0f, &d) == -1);

    float am = 0.0f;
    check("am_ok", air_mass(90.0f, &am) == 0);
    check("am_zenith_near_one", fabsf(am - 1.0f) < 0.01f);

    float am_low = 0.0f;
    air_mass(5.0f, &am_low);
    check("am_grows_low", am_low > am * 5.0f);

    float am0 = 0.0f;
    air_mass(0.0f, &am0);
    check("am_horizon_about_38", am0 > 30.0f && am0 < 45.0f);

    check("transmittance_full", fabsf(transmittance(0.0f, 0.5f) - 1.0f) < 1e-6f);
    check("transmittance_drops", transmittance(5.0f, 0.5f) < 0.2f);
    check("bad_airmass", transmittance(-1.0f, 0.5f) < 0.0f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
