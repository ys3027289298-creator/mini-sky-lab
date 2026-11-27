/* stars: sidereal rotation axis, star-trail radius, and the exposure ceiling.

   Frame: +x north, +y up (zenith), +z east.
   The visible celestial pole sits at altitude |latitude|; that identity is
   what pins the rotation axis. Each star's trail is a small circle around
   that axis whose angular radius is 90 - declination, which does not depend
   on latitude at all. Latitude only moves the center in the sky.

   On a camera aimed at the pole, a star at angular radius R sits at image
   radius f*tan(R) pixels. In a shot of t seconds it sweeps omega*t radians
   about the pole, moving f*tan(R)*omega*t pixels. The near-pole end of the
   frame moves ~0; the corner moves (half-diagonal)*omega*t. When that
   difference crosses a few pixels, dots read as arcs. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

#define SIDEREAL_DAY 86164.0905                 /* seconds, not 86400 */
#define OMEGA (2.0 * M_PI / SIDEREAL_DAY)       /* rad/s about the pole */

typedef struct { double x, y, z; } V3;

static V3 v3(double x, double y, double z) { V3 r = {x, y, z}; return r; }
static double dot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static V3 add(V3 a, V3 b) { return v3(a.x+b.x, a.y+b.y, a.z+b.z); }
static V3 mul(V3 a, double s) { return v3(a.x*s, a.y*s, a.z*s); }
static double norm(V3 a) { return sqrt(dot(a, a)); }
static V3 normalize(V3 a) {
    double n = norm(a);
    if (n < 1e-15) return v3(0.0, 0.0, 0.0);
    return mul(a, 1.0 / n);
}
static double deg2rad(double d) { return d * M_PI / 180.0; }
static double rad2deg(double r) { return r * 180.0 / M_PI; }

/* unit vector toward the visible celestial pole.
   The north pole is at (cos lat, sin lat, 0); from the southern hemisphere
   the south pole is the one above the horizon, at altitude |lat|. */
static int visible_pole_axis(double lat_deg, V3* out) {
    if (lat_deg < -90.0 || lat_deg > 90.0) return -1;
    double phi = deg2rad(lat_deg);
    V3 north = v3(cos(phi), sin(phi), 0.0);
    *out = (lat_deg >= 0.0) ? north : mul(north, -1.0);
    return 0;
}

/* the identity the axis has to satisfy: pole altitude == |latitude| */
static int pole_altitude(double lat_deg, double* out) {
    if (lat_deg < -90.0 || lat_deg > 90.0) return -1;
    *out = fabs(lat_deg);
    return 0;
}

/* altitude of a direction above the horizon */
static double altitude_deg(V3 d) {
    double y = normalize(d).y;
    if (y < -1.0) y = -1.0;
    if (y > 1.0) y = 1.0;
    return rad2deg(asin(y));
}

/* direction of a star from declination and hour angle. At hour angle 0 the
   star is on the meridian; its altitude is then 90 - |lat - dec|. */
static int star_dir(double lat_deg, double dec_deg, double hour_angle_deg, V3* out) {
    if (lat_deg < -90.0 || lat_deg > 90.0) return -1;
    if (dec_deg < -90.0 || dec_deg > 90.0) return -1;
    double phi = deg2rad(lat_deg);
    double d = deg2rad(dec_deg);
    double h = deg2rad(hour_angle_deg);
    V3 pole = v3(cos(phi), sin(phi), 0.0);          /* north pole */
    V3 meridian = v3(-sin(phi), cos(phi), 0.0);     /* toward the meridian */
    V3 east = v3(0.0, 0.0, 1.0);
    *out = normalize(add(mul(pole, sin(d)),
                         mul(add(mul(meridian, cos(h)), mul(east, sin(h))), cos(d))));
    return 0;
}

/* angular radius of a star's trail about the pole */
static int trail_radius_deg(double dec_deg, double* out) {
    if (dec_deg < -90.0 || dec_deg > 90.0) return -1;
    *out = 90.0 - dec_deg;
    return 0;
}

/* focal length in pixels from vertical field of view and frame height */
static int focal_px(double fov_deg, double height_px, double* out) {
    if (fov_deg <= 0.0 || fov_deg >= 180.0 || height_px <= 0.0) return -1;
    *out = (0.5 * height_px) / tan(0.5 * deg2rad(fov_deg));
    return 0;
}

/* angular radius of the frame corner seen from the pole, when the pole is
   centered on screen */
static int corner_radius_deg(double fov_deg, double width_px, double height_px,
                             double* out) {
    double f = 0.0;
    if (focal_px(fov_deg, height_px, &f) != 0) return -1;
    if (width_px <= 0.0) return -1;
    double r_px = 0.5 * sqrt(width_px*width_px + height_px*height_px);
    *out = rad2deg(atan(r_px / f));
    return 0;
}

/* pixel displacement of a star at angular radius radius_deg, after the
   sky has turned swept_deg about the pole. Exact for the tangential step,
   assuming a gnomonic (rectilinear) frame centered on the pole. */
static int trail_px(double f_px, double radius_deg, double swept_deg, double* out) {
    if (radius_deg < 0.0 || radius_deg >= 89.9) return -1;
    if (swept_deg < 0.0) return -1;
    *out = f_px * tan(deg2rad(radius_deg)) * deg2rad(swept_deg);
    return 0;
}

/* the quantity that actually reads as an arc: how much more the far end of
   the frame moves than the near end. Both radii are angular distances from
   the rotation center (the pole). */
static int trail_delta_px(double f_px, double near_deg, double far_deg,
                          double swept_deg, double* out) {
    if (near_deg < 0.0 || far_deg >= 89.9 || far_deg < near_deg) return -1;
    if (swept_deg < 0.0) return -1;
    *out = f_px * (tan(deg2rad(far_deg)) - tan(deg2rad(near_deg))) *
           deg2rad(swept_deg);
    return 0;
}

/* exposure at which the fastest in-frame star moves threshold_px away from
   where it started (the near-pole end is treated as fixed). radius_px is the
   star's distance from the screen's rotation center. */
static int max_exposure_sec(double radius_px, double threshold_px, double* out) {
    if (radius_px <= 0.0 || threshold_px <= 0.0) return -1;
    *out = threshold_px / (radius_px * OMEGA);
    return 0;
}

/* same ceiling written from a pair of on-screen radii, so a pole that is
   not exactly at a frame end can be handled: only their difference matters */
static int max_exposure_span(double near_px, double far_px, double threshold_px,
                             double* out) {
    if (far_px <= near_px || near_px < 0.0 || threshold_px <= 0.0) return -1;
    *out = threshold_px / ((far_px - near_px) * OMEGA);
    return 0;
}

/* declination at which a trail is exactly threshold_px long in a shot of
   exposure_sec: everything north of this stays dot-like. */
static int pivot_dec_deg(double f_px, double radius_px, double threshold_px,
                         double exposure_sec, double* out) {
    if (f_px <= 0.0 || radius_px <= 0.0 || exposure_sec <= 0.0) return -1;
    /* tan(R) = threshold / (f * omega * t); any positive value is a legal
       radius below 90 deg */
    double tan_r = threshold_px / (f_px * OMEGA * exposure_sec);
    *out = 90.0 - rad2deg(atan(tan_r));
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    double a = 0.0;
    V3 p;

    /* the axis identity at the three reference latitudes */
    check("pole_alt_0", pole_altitude(0.0, &a) == 0 && fabs(a - 0.0) < 1e-9);
    check("pole_alt_40", pole_altitude(40.0, &a) == 0 && fabs(a - 40.0) < 1e-9);
    check("pole_alt_60", pole_altitude(60.0, &a) == 0 && fabs(a - 60.0) < 1e-9);
    check("pole_alt_south", pole_altitude(-35.0, &a) == 0 && fabs(a - 35.0) < 1e-9);
    check("bad_lat", pole_altitude(120.0, &a) == -1);

    check("pole_axis_unit", visible_pole_axis(40.0, &p) == 0 &&
          fabs(norm(p) - 1.0) < 1e-9);
    check("pole_axis_matches_alt", fabs(altitude_deg(p) - 40.0) < 1e-9);
    check("south_pole_up", visible_pole_axis(-35.0, &p) == 0 &&
          fabs(altitude_deg(p) - 35.0) < 1e-9);

    /* a star's angular distance to the pole is 90 - dec, at every hour
       angle and every latitude: that is the trail radius */
    int ok_radius = 1, ok_alt = 1;
    for (int li = 0; li < 3; li++) {
        double lat = (double[]){0.0, 40.0, 60.0}[li];
        visible_pole_axis(lat, &p);
        for (int di = 0; di < 5; di++) {
            double dec = (double[]){-60.0, -10.0, 0.0, 40.0, 80.0}[di];
            for (int hi = 0; hi < 4; hi++) {
                double ha = (double[]){0.0, 45.0, 90.0, 180.0}[hi];
                V3 s;
                star_dir(lat, dec, ha, &s);
                double ang = rad2deg(acos(fmin(1.0, fmax(-1.0, dot(s, p)))));
                if (fabs(ang - (90.0 - dec)) > 1e-9) ok_radius = 0;
                if (hi == 0) {
                    double alt = 90.0 - fabs(lat - dec);
                    if (fabs(altitude_deg(s) - alt) > 1e-9) ok_alt = 0;
                }
            }
        }
    }
    check("radius_is_90_minus_dec", ok_radius);
    check("meridian_altitude", ok_alt);
    check("radius_pole_zero", trail_radius_deg(90.0, &a) == 0 && fabs(a) < 1e-12);
    check("radius_equator_90", trail_radius_deg(0.0, &a) == 0 && fabs(a - 90.0) < 1e-12);
    check("bad_dec", trail_radius_deg(91.0, &a) == -1);

    /* one sidereal day puts every star back where it started: 360 deg */
    check("full_turn", fabs(rad2deg(OMEGA * SIDEREAL_DAY) - 360.0) < 1e-9);

    /* frame geometry: 1080p, 60 deg vertical FOV, 16:9 */
    double f = 0.0, rc = 0.0;
    check("focal_ok", focal_px(60.0, 1080.0, &f) == 0);
    check("focal_1080p", fabs(f - 935.3074) < 1e-3);
    check("corner_ok", corner_radius_deg(60.0, 1920.0, 1080.0, &rc) == 0);
    check("corner_49_66", fabs(rc - 49.663503) < 1e-5);

    /* the corner is a half-diagonal from the screen center, so its pixel
       radius -- and therefore the exposure limit -- does not depend on FOV */
    double f2 = 0.0, rc2 = 0.0, f3 = 0.0, rc3 = 0.0;
    focal_px(30.0, 1080.0, &f2);
    corner_radius_deg(30.0, 1920.0, 1080.0, &rc2);
    focal_px(90.0, 1080.0, &f3);
    corner_radius_deg(90.0, 1920.0, 1080.0, &rc3);
    check("corner_px_fov_invariant",
          fabs(f * tan(deg2rad(rc)) - f2 * tan(deg2rad(rc2))) < 1e-6 &&
          fabs(f * tan(deg2rad(rc)) - f3 * tan(deg2rad(rc3))) < 1e-6);
    check("corner_px_is_half_diagonal",
          fabs(f * tan(deg2rad(rc)) - 0.5 * hypot(1920.0, 1080.0)) < 1e-6);

    /* trail grows linearly with time; near-pole stars barely move */
    double d1 = 0.0, d2 = 0.0, dn = 0.0;
    trail_px(f, 0.0, OMEGA * 86164.0905 * 180.0 / M_PI, &dn);
    trail_px(f, 10.0, 0.1, &d1);
    trail_px(f, 10.0, 0.2, &d2);
    check("trail_zero_at_pole", fabs(dn) < 1e-12);
    check("trail_linear_time", fabs(d2 - 2.0 * d1) < 1e-9);
    check("trail_bad_radius", trail_px(f, 90.0, 0.1, &d1) == -1);

    /* exposure ceiling: 2 px budget, 1080p frame */
    double halfdiag = 0.5 * hypot(1920.0, 1080.0);
    double T = 0.0;
    check("max_exp_ok", max_exposure_sec(halfdiag, 2.0, &T) == 0);
    check("max_exp_1080p_2px", fabs(T - 24.900624) < 1e-5);
    check("max_exp_1080p_1px", max_exposure_sec(halfdiag, 1.0, &a) == 0 &&
          fabs(a - 12.450312) < 1e-5);
    check("max_exp_1080p_3px", max_exposure_sec(halfdiag, 3.0, &a) == 0 &&
          fabs(a - 37.350936) < 1e-5);
    /* 4K doubles the pixel radius, so the ceiling halves */
    check("max_exp_4k", max_exposure_sec(0.5 * hypot(3840.0, 2160.0), 2.0, &a) == 0 &&
          fabs(a - T / 2.0) < 1e-9);
    check("bad_exposure_args", max_exposure_sec(0.0, 2.0, &a) == -1);

    /* the displacement *difference* is what turns dots into arcs */
    double from_zero = 0.0, from_pair = 0.0, same = 0.0;
    trail_px(f, rc, rad2deg(OMEGA * T), &from_zero);
    trail_delta_px(f, 0.0, rc, rad2deg(OMEGA * T), &from_pair);
    trail_delta_px(f, rc, rc, 1.0, &same);
    check("delta_equals_trail_from_zero", fabs(from_pair - from_zero) < 1e-12);
    check("delta_zero_when_equal", fabs(same) < 1e-15);
    check("delta_needs_far_outer",
          trail_delta_px(f, rc, 10.0, 0.1, &a) == -1);

    /* when the pole sits inside the frame rather than at a corner, the
       near end is not 0 px, so the span -- and the ceiling -- is shorter */
    double span_T = 0.0;
    check("span_same_at_pole", max_exposure_span(0.0, halfdiag, 2.0, &span_T) == 0 &&
          fabs(span_T - T) < 1e-12);
    double near_px = 100.0, span_T2 = 0.0, delta_at_span = 0.0;
    check("span_ok", max_exposure_span(near_px, halfdiag, 2.0, &span_T2) == 0);
    trail_delta_px(f, rad2deg(atan(near_px / f)), rc, rad2deg(OMEGA * span_T2),
                   &delta_at_span);
    check("span_hits_threshold", fabs(delta_at_span - 2.0) < 1e-9);
    check("span_allows_longer", span_T2 > T);
    check("bad_span", max_exposure_span(halfdiag, 100.0, 2.0, &a) == -1);

    /* at the ceiling, the corner star has moved exactly the budget, and the
       declination where a trail is that long is the frame corner's dec */
    double corner_true = 0.0;
    trail_px(f, rc, rad2deg(OMEGA * T), &corner_true);
    check("ceiling_matches_corner", fabs(corner_true - 2.0) < 1e-9);
    double pivot = 0.0;
    check("pivot_ok", pivot_dec_deg(f, halfdiag, 2.0, T, &pivot) == 0);
    check("pivot_is_corner_dec", fabs(pivot - (90.0 - rc)) < 1e-6);
    check("pivot_north_of_corner", pivot > 40.0 && pivot < 41.0);
    check("bad_pivot", pivot_dec_deg(f, halfdiag, 2.0, 0.0, &a) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
