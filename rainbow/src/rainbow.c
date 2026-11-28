/* rainbow: Descartes deviation angle for the primary bow, and the drawing
   parameters derived from its extremum.

   Light enters a water sphere, refracts to r, reflects once inside, and
   refracts out.  With incidence i and sin i = n sin r the total deflection is

       D(i) = 180 + 2i - 4r(i)                                        [deg]

   D has a minimum, so rays crowd around D_min (the rainbow ray).  Setting
   dD/di = 0 gives

       cos^2 i = (n^2 - 1) / 3

   For water (n ~ 4/3) i_c ~ 59.4 deg and D_min ~ 138 deg, so the bow is a
   ring of radius 180 - D_min ~ 42 deg centred on the *anti-solar* point.
   Red has the smaller n, hence the larger D_min and the larger radius: red
   outside, violet inside.  (The secondary bow has two internal reflections;
   not modelled here.)
*/
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define DEG (180.0f / M_PI)
#define RAD (M_PI / 180.0f)

/* Standard red and violet ends of the visible band, in nm. */
#define LAMBDA_RED    656.0f
#define LAMBDA_VIOLET 405.0f

typedef struct { float x, y, z; } V3;

/* Cauchy two-term dispersion for water, fits the visible band to ~1e-4.
   n decreases with wavelength; that is the whole reason for the colour
   order. */
static int water_index(float lambda_nm, float* out) {
    if (lambda_nm < 300.0f || lambda_nm > 1100.0f) return -1; /* fit range */
    *out = 1.3237f + 3140.0f / (lambda_nm * lambda_nm);
    return 0;
}

/* Deflection of a ray that refracts in, reflects once, refracts out.
   incidence_deg is measured from the surface normal (0..90). */
static int deviation(float incidence_deg, float n, float* out) {
    if (n <= 1.0f) return -1;                        /* no refraction */
    if (incidence_deg < 0.0f || incidence_deg > 90.0f) return -2;
    float s = sinf(incidence_deg * RAD) / n;
    if (s > 1.0f) return -2;
    float r = asinf(s) * DEG;
    *out = 180.0f + 2.0f * incidence_deg - 4.0f * r;
    return 0;
}

/* Incidence whose ray has dD/di = 0: cos^2 i = (n^2 - 1)/3.
   Requires 1 < n < 2 so the root is physical. */
static int critical_incidence(float n, float* out_deg) {
    if (n <= 1.0f || n >= 2.0f) return -1;
    float c2 = (n * n - 1.0f) / 3.0f;
    *out_deg = acosf(sqrtf(c2)) * DEG;
    return 0;
}

/* The extremal deflection D_min. */
static int rainbow_angle(float n, float* out_deg) {
    float ic = 0.0f;
    int rc = critical_incidence(n, &ic);
    if (rc != 0) return rc;
    return deviation(ic, n, out_deg);
}

/* Draw parameters for one wavelength: the ring radius (angle away from the
   anti-solar point) and the corresponding extremal deflection. */
typedef struct {
    float lambda_nm;
    float n;
    float radius_deg;   /* 180 - D_min: where this colour is drawn */
    float d_min_deg;    /* D_min itself */
} BowBand;

static int bow_band(float lambda_nm, BowBand* out) {
    float n = 0.0f, dmin = 0.0f;
    if (water_index(lambda_nm, &n) != 0) return -1;
    if (rainbow_angle(n, &dmin) != 0) return -2;
    out->lambda_nm = lambda_nm;
    out->n = n;
    out->d_min_deg = dmin;
    out->radius_deg = 180.0f - dmin;
    return 0;
}

/* Everything the renderer needs to place the primary bow.  Colours are
   ordered by radius: violet at radius_inner_deg, red at radius_outer_deg. */
typedef struct {
    V3 center;              /* unit vector to the bow centre = -sun */
    float radius_inner_deg; /* violet edge */
    float radius_outer_deg; /* red edge */
    float width_deg;        /* outer - inner, the band's angular width */
} BowDraw;

static int bow_draw(V3 sun, BowDraw* out) {
    float len = sqrtf(sun.x*sun.x + sun.y*sun.y + sun.z*sun.z);
    if (len < 1e-6f) return -1;
    BowBand red, violet;
    if (bow_band(LAMBDA_RED, &red) != 0) return -2;
    if (bow_band(LAMBDA_VIOLET, &violet) != 0) return -2;
    out->center.x = -sun.x / len;
    out->center.y = -sun.y / len;
    out->center.z = -sun.z / len;
    out->radius_inner_deg = violet.radius_deg;
    out->radius_outer_deg = red.radius_deg;
    out->width_deg = red.radius_deg - violet.radius_deg;
    return 0;
}

/* Colour ramp across the band, t = 0 at the violet edge, t = 1 at red.
   Returns 0..1 linear rgb. */
static int bow_color(float t, float rgb[3]) {
    static const float stops[5][3] = {
        {0.35f, 0.00f, 1.00f},  /* violet */
        {0.00f, 0.20f, 1.00f},  /* blue   */
        {0.00f, 0.90f, 0.20f},  /* green  */
        {1.00f, 0.90f, 0.00f},  /* yellow */
        {1.00f, 0.00f, 0.00f},  /* red    */
    };
    if (t < 0.0f) t = 0.0f;
    if (t > 1.0f) t = 1.0f;
    float x = t * 4.0f;
    int i = (int)x;
    if (i > 3) i = 3;
    float f = x - (float)i;
    for (int k = 0; k < 3; k++)
        rgb[k] = stops[i][k] + f * (stops[i + 1][k] - stops[i][k]);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float nred = 0.0f, nviolet = 0.0f;
    check("index_ok", water_index(LAMBDA_RED, &nred) == 0 &&
                      water_index(LAMBDA_VIOLET, &nviolet) == 0);
    check("red_index_smaller", nred < nviolet);
    check("bad_lambda", water_index(0.0f, &nred) == -1);

    /* textbook n = 4/3: D_min ~ 137.97 deg, ring radius ~ 42.03 deg */
    float d43 = 0.0f;
    check("deviation_ok", rainbow_angle(4.0f / 3.0f, &d43) == 0);
    check("four_thirds_radius_42", fabsf(180.0f - d43 - 42.03f) < 0.1f);
    check("deflects_back", d43 > 130.0f && d43 < 150.0f);

    /* the closed-form critical point really zeroes dD/di, and D_min is a
       minimum: both neighbours deflect by more, i.e. back toward the sun */
    float ic = 0.0f;
    check("critical_ok", critical_incidence(4.0f / 3.0f, &ic) == 0);
    float dm = 0.0f, dp = 0.0f;
    deviation(ic - 2.0f, 4.0f / 3.0f, &dm);
    deviation(ic + 2.0f, 4.0f / 3.0f, &dp);
    check("extremum_is_min", dm > d43 && dp > d43);

    BowBand red, violet;
    check("band_ok", bow_band(LAMBDA_RED, &red) == 0 &&
                     bow_band(LAMBDA_VIOLET, &violet) == 0);
    check("red_radius_larger", red.radius_deg > violet.radius_deg);
    check("red_near_42_4", fabsf(red.radius_deg - 42.37f) < 0.1f);
    check("violet_near_40_7", fabsf(violet.radius_deg - 40.67f) < 0.1f);
    check("spread_near_1_7", fabsf((red.radius_deg - violet.radius_deg) - 1.70f) < 0.1f);

    /* the bow centre is the anti-solar point, whatever the sun direction */
    V3 sun = { 0.3f, 0.8f, -0.5f };
    BowDraw draw;
    check("draw_ok", bow_draw(sun, &draw) == 0);
    float sl = sqrtf(sun.x*sun.x + sun.y*sun.y + sun.z*sun.z);
    check("center_is_antisolar",
          fabsf(draw.center.x + sun.x / sl) < 1e-5f &&
          fabsf(draw.center.y + sun.y / sl) < 1e-5f &&
          fabsf(draw.center.z + sun.z / sl) < 1e-5f);
    check("inner_is_violet_radius", fabsf(draw.radius_inner_deg - violet.radius_deg) < 1e-5f);
    check("outer_is_red_radius", fabsf(draw.radius_outer_deg - red.radius_deg) < 1e-5f);
    check("width_is_red_violet_span",
          fabsf(draw.width_deg - (red.radius_deg - violet.radius_deg)) < 1e-5f);
    V3 zero = { 0.0f, 0.0f, 0.0f };
    check("bad_sun", bow_draw(zero, &draw) == -1);

    /* colour order: violet at t=0 (inner), red at t=1 (outer) */
    float inner[3], outer[3], mid[3];
    bow_color(0.0f, inner);
    bow_color(1.0f, outer);
    bow_color(0.5f, mid);
    check("inner_bluish", inner[2] > 0.9f && inner[0] < 0.5f);
    check("outer_red", outer[0] > 0.9f && outer[2] < 0.1f);
    check("middle_greenish", mid[1] > 0.5f);

    /* headline numbers */
    printf("d_min_deg=%.2f\n", red.d_min_deg);
    printf("radius_red_deg=%.2f\n", red.radius_deg);
    printf("d_min_violet_deg=%.2f\n", violet.d_min_deg);
    printf("radius_violet_deg=%.2f\n", violet.radius_deg);
    printf("red_violet_dmin_gap_deg=%.2f\n",
           violet.d_min_deg - red.d_min_deg);
    printf("band_width_deg=%.2f\n", draw.width_deg);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
