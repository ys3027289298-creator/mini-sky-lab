
/* fog: distance fog and height fog, with optical depth integration. */
#include <stdio.h>
#include <string.h>
#include <math.h>

/* exponential squared distance fog */
static float fog_distance(float dist, float density, float falloff) {
    if (density < 0.0f || falloff <= 0.0f || dist < 0.0f) return -1.0f;
    float d = density * dist;
    return 1.0f - expf(-d * d * falloff);
}

/* height fog: density decays exponentially with altitude.
   optical depth along a straight path between two heights. */
static int fog_height(float y0, float y1, float base_density, float scale_height, float* out) {
    if (base_density < 0.0f || scale_height <= 0.0f) return -1;
    /* integral of exp(-y/H) dy from y0 to y1 divided by (y1-y0) when y1!=y0 */
    float dy = y1 - y0;
    if (fabsf(dy) < 1e-6f) {
        *out = base_density * expf(-y0 / scale_height);
        return 0;
    }
    float e0 = expf(-y0 / scale_height);
    float e1 = expf(-y1 / scale_height);
    *out = base_density * scale_height * (e0 - e1) / dy;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    check("fog_zero_dist", fabsf(fog_distance(0.0f, 0.1f, 1.0f)) < 1e-6f);
    check("fog_grows", fog_distance(10.0f, 0.1f, 1.0f) < fog_distance(30.0f, 0.1f, 1.0f));
    check("fog_bounded", fog_distance(1e6f, 0.1f, 1.0f) <= 1.0f);
    check("fog_density_matters", fog_distance(20.0f, 0.2f, 1.0f) > fog_distance(20.0f, 0.1f, 1.0f));
    check("bad_fog", fog_distance(10.0f, -1.0f, 1.0f) < 0.0f);

    float d = 0.0f;
    check("height_ok", fog_height(0.0f, 100.0f, 0.1f, 50.0f, &d) == 0);
    check("height_positive", d > 0.0f);

    /* going up should reduce average density */
    float up = 0.0f, down = 0.0f;
    fog_height(0.0f, 200.0f, 0.1f, 50.0f, &up);
    fog_height(200.0f, 0.0f, 0.1f, 50.0f, &down);
    check("height_symmetric", fabsf(up - down) < 1e-5f);

    float base = 0.0f;
    fog_height(0.0f, 100.0f, 0.1f, 50.0f, &base);
    float high = 0.0f;
    fog_height(500.0f, 600.0f, 0.1f, 50.0f, &high);
    check("high_altitude_thinner", high < base * 0.01f);

    /* zero-length path returns local density */
    float local = 0.0f;
    fog_height(50.0f, 50.0f, 0.1f, 50.0f, &local);
    check("zero_length_local", fabsf(local - 0.1f * expf(-1.0f)) < 1e-5f);

    check("bad_height_fog", fog_height(0.0f, 1.0f, -1.0f, 50.0f, &d) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
