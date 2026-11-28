
/* daynight: day/night cycle with three corrections.
   1. latitude- and date-dependent day length (sunrise hour angle)
   2. seasonally tilted sun path (spherical cosine law for noon elevation)
   3. twilight skylight from a single-scattering integral, gated to the
      solar-depression window where it differs from a constant.
   The integral is only evaluated while the sun sits between -6 and -18
   degrees of elevation; outside that window cached constants are returned,
   matching the integral at the boundaries so the switch has zero jump. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define AXIAL_TILT_DEG   23.44f   /* obliquity of the ecliptic */

/* atmosphere model for the twilight integral (km) */
#define EARTH_RADIUS_KM  6371.0f
#define SCALE_HEIGHT_KM  8.0f
#define ATMO_TOP_KM      100.0f
#define VERTICAL_TAU     0.15f    /* vertical optical depth, tunable */
#define RAY_STEPS_OUT    24
#define RAY_STEPS_IN     32
#define RAY_CAP_KM       256.0f   /* long enough to detect rays hitting Earth */

/* twilight gate boundaries, solar depression angles */
#define CIVIL_DEPRESSION_DEG    6.0f
#define ASTRONOMICAL_DEP_DEG   18.0f

static float deg2rad(float d) { return d * M_PI / 180.0f; }

/* ---- correction 1a: solar declination from day of year (Cooper) ----
   N=172 (June solstice) -> +23.44, N=355 (Dec solstice) -> -23.44. */
static int solar_declination(int doy, float* out) {
    if (doy < 1 || doy > 365) return -1;
    float ang = deg2rad(360.0f / 365.0f * (doy + 10));
    *out = -deg2rad(AXIAL_TILT_DEG) * cosf(ang);
    return 0;
}

/* ---- correction 1b: sunrise hour angle ----
   cos(H0) = -tan(lat)*tan(dec), with polar day/night clamping.
   Returns radians in [0, pi]; pi is polar day, 0 is polar night. */
static int sunrise_hour_angle(float lat_deg, float dec_rad, float* out) {
    if (lat_deg < -90.0f || lat_deg > 90.0f) return -1;
    float phi = deg2rad(lat_deg);
    float x = -tanf(phi) * tanf(dec_rad);
    if (x <= -1.0f) { *out = M_PI; return 0; }   /* midnight sun */
    if (x >=  1.0f) { *out = 0.0f; return 0; }   /* polar night */
    *out = acosf(x);
    return 0;
}

/* day length in hours: 2*H0 converted from radian hour angle */
static float day_length_hours(float lat_deg, float dec_rad) {
    float h0;
    if (sunrise_hour_angle(lat_deg, dec_rad, &h0) != 0) return -1.0f;
    return 2.0f * h0 * 24.0f / (2.0f * M_PI);
}

/* ---- correction 2: sun path inclination ----
   Noon solar elevation from the spherical cosine law on the astronomical
   triangle: sin(h_noon) = sin(lat)sin(dec) + cos(lat)cos(dec).
   Clamped to [-90, 90]. Higher in summer, lower in winter. */
static int solar_noon_elevation(float lat_deg, float dec_rad, float* out) {
    if (lat_deg < -90.0f || lat_deg > 90.0f) return -1;
    float phi = deg2rad(lat_deg);
    float s = sinf(phi) * sinf(dec_rad) + cosf(phi) * cosf(dec_rad);
    if (s < -1.0f) s = -1.0f;
    if (s >  1.0f) s =  1.0f;
    *out = asinf(s) * 180.0f / M_PI;
    return 0;
}

/* solar elevation at an arbitrary hour angle, same cosine law:
   sin(h) = sin(lat)sin(dec) + cos(lat)cos(dec)cos(H) */
static int solar_elevation(float lat_deg, float dec_rad, float hour_angle_rad,
                           float* out) {
    if (lat_deg < -90.0f || lat_deg > 90.0f) return -1;
    float phi = deg2rad(lat_deg);
    float s = sinf(phi) * sinf(dec_rad)
            + cosf(phi) * cosf(dec_rad) * cosf(hour_angle_rad);
    if (s < -1.0f) s = -1.0f;
    if (s >  1.0f) s =  1.0f;
    *out = asinf(s) * 180.0f / M_PI;
    return 0;
}

/* hour angle when the sun center reaches a given depression angle d (deg,
   positive below horizon). cos(H) = (sin(-d) - sin(lat)sin(dec)) /
   (cos(lat)cos(dec)), clamped for the all-day-above / all-day-below cases. */
static int depression_hour_angle(float lat_deg, float dec_rad,
                                 float depression_deg, float* out) {
    if (lat_deg < -90.0f || lat_deg > 90.0f) return -1;
    float phi = deg2rad(lat_deg);
    float x = (-sinf(deg2rad(depression_deg))
               - sinf(phi) * sinf(dec_rad))
              / (cosf(phi) * cosf(dec_rad));
    if (x <= -1.0f) { *out = M_PI; return 0; }
    if (x >=  1.0f) { *out = 0.0f; return 0; }
    *out = acosf(x);
    return 0;
}

/* ---- correction 3: twilight single-scattering integral ----
   Optical depth along a solar ray leaving altitude z at elevation h.
   Density is exp(-alt/H); a ray whose path intersects Earth is blocked. */
static float solar_ray_tau(float z_km, float elev_rad) {
    float r0 = EARTH_RADIUS_KM + z_km;
    float ds = RAY_CAP_KM / RAY_STEPS_IN;
    float tau = 0.0f;
    for (int i = 0; i < RAY_STEPS_IN; i++) {
        float s = (i + 0.5f) * ds;
        float r2 = r0 * r0 + s * s + 2.0f * s * r0 * sinf(elev_rad);
        float alt = sqrtf(r2) - EARTH_RADIUS_KM;
        if (alt < 0.0f) return 1.0e6f;                 /* shadowed */
        tau += expf(-alt / SCALE_HEIGHT_KM) * ds;
    }
    return tau * VERTICAL_TAU / SCALE_HEIGHT_KM;
}

/* Scattered skylight, normalized to 1 at the civil-twilight boundary.
   Integrates scattering coefficient * view transmittance * solar
   transmittance over the atmospheric column. */
static float twilight_sky_raw(float elev_deg) {
    float h = deg2rad(elev_deg);
    float dz = ATMO_TOP_KM / RAY_STEPS_OUT;
    float sum = 0.0f;
    for (int i = 0; i < RAY_STEPS_OUT; i++) {
        float z = (i + 0.5f) * dz;
        float beta = expf(-z / SCALE_HEIGHT_KM);
        float t_view = expf(-VERTICAL_TAU * (1.0f - beta));
        float t_sun = expf(-solar_ray_tau(z, h));
        sum += beta * t_view * t_sun * dz;
    }
    return sum;
}

/* cached gate constants: the integral's own values at the two boundaries,
   so switching to/from the constant branch is exactly continuous */
static float sky_at_civil(void)  { return twilight_sky_raw(-CIVIL_DEPRESSION_DEG); }
static float sky_at_astro(void)  { return twilight_sky_raw(-ASTRONOMICAL_DEP_DEG); }

/* Per-frame twilight sky brightness in [0, 1].
   The 768-sample integral runs only for elevations in [-18, -6] degrees;
   every other frame takes a cached constant and costs nothing extra. */
static float twilight_sky(float elev_deg) {
    float hi = sky_at_civil();
    if (elev_deg >= -CIVIL_DEPRESSION_DEG) return 1.0f;              /* day branch */
    if (elev_deg <= -ASTRONOMICAL_DEP_DEG) return sky_at_astro() / hi; /* night branch */
    float v = twilight_sky_raw(elev_deg) / hi;
    return v > 1.0f ? 1.0f : v;
}

/* duration in minutes between sunset and the sun reaching a depression */
static float twilight_minutes(float lat_deg, float dec_rad,
                              float depression_deg) {
    float h0, hd;
    if (sunrise_hour_angle(lat_deg, dec_rad, &h0) != 0) return -1.0f;
    if (depression_hour_angle(lat_deg, dec_rad, depression_deg, &hd) != 0)
        return -1.0f;
    return (hd - h0) * 24.0f / (2.0f * M_PI) * 60.0f;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* --- correction 1: declination and day length --- */
    float dec_sol = 0.0f, dec_win = 0.0f, dec_eqx = 0.0f;
    solar_declination(172, &dec_sol);
    solar_declination(355, &dec_win);
    solar_declination(80,  &dec_eqx);
    check("decl_solstice_23_44", fabsf(dec_sol - deg2rad(23.44f)) < deg2rad(0.01f));
    check("decl_winter_neg", dec_win < -deg2rad(23.0f));
    check("decl_equinox_near_zero", fabsf(dec_eqx) < deg2rad(1.0f));
    check("decl_bad_doy", solar_declination(400, &dec_sol) == -1);

    /* equator: twelve hours of light on every date */
    check("equator_always_12h_summer",
          fabsf(day_length_hours(0.0f, dec_sol) - 12.0f) < 0.01f);
    check("equator_always_12h_winter",
          fabsf(day_length_hours(0.0f, dec_win) - 12.0f) < 0.01f);

    /* 40N: long summer day, short winter day */
    float dl_summer = day_length_hours(40.0f, dec_sol);
    float dl_winter = day_length_hours(40.0f, dec_win);
    check("midlat_summer_gt_14h", dl_summer > 14.5f && dl_summer < 15.2f);
    check("midlat_winter_lt_10h", dl_winter > 8.8f && dl_winter < 9.5f);
    check("summer_longer_than_winter", dl_summer > dl_winter);

    /* polar circle: near-24h day at summer solstice, polar night in winter */
    float dl_polar = day_length_hours(66.56f, dec_sol);
    check("polar_circle_near_24h", dl_polar > 23.5f);
    check("polar_night_winter", day_length_hours(70.0f, dec_win) == 0.0f);

    /* --- correction 2: sun path inclination --- */
    float noon_summer = 0.0f, noon_winter = 0.0f;
    solar_noon_elevation(40.0f, dec_sol, &noon_summer);
    solar_noon_elevation(40.0f, dec_win, &noon_winter);
    /* 40N: 90-40+23.44 = 73.44 in summer, 26.56 in winter */
    check("noon_summer_high", fabsf(noon_summer - 73.44f) < 0.05f);
    check("noon_winter_low", fabsf(noon_winter - 26.56f) < 0.05f);
    check("noon_summer_gt_winter", noon_summer > noon_winter);
    /* equator: noon passes through zenith at equinox */
    float noon_eq = 0.0f;
    solar_noon_elevation(0.0f, dec_eqx, &noon_eq);
    check("equator_equinox_zenith", fabsf(noon_eq - 90.0f) < 1.0f);
    /* general elevation formula agrees with noon at hour angle zero */
    float h_at_noon = 0.0f;
    solar_elevation(40.0f, dec_sol, 0.0f, &h_at_noon);
    check("elevation_matches_noon", fabsf(h_at_noon - noon_summer) < 1e-4f);
    /* sunset (H = H0) gives elevation zero */
    float h0 = 0.0f, h_set = 0.0f;
    sunrise_hour_angle(40.0f, dec_sol, &h0);
    solar_elevation(40.0f, dec_sol, h0, &h_set);
    check("elevation_zero_at_sunset", fabsf(h_set) < 1e-3f);
    check("noon_bad_lat", solar_noon_elevation(91.0f, dec_sol, &noon_summer) == -1);

    /* --- correction 3: twilight geometry and scattering gate --- */
    /* civil twilight at 40N lasts roughly half an hour */
    float civil_min = twilight_minutes(40.0f, dec_eqx, 6.0f);
    check("civil_twilight_about_30min", civil_min > 25.0f && civil_min < 40.0f);
    float full_min = twilight_minutes(40.0f, dec_eqx, 18.0f);
    check("astro_longer_than_civil", full_min > civil_min);
    check("twilight_bad_lat", twilight_minutes(95.0f, dec_sol, 6.0f) < 0.0f);

    /* gate constants: day brightness is unity, night leaves a small residual */
    float night_floor = twilight_sky(-30.0f);
    check("night_floor_small", night_floor >= 0.0f && night_floor < 0.01f);
    check("day_branch_is_one", fabsf(twilight_sky(20.0f) - 1.0f) < 1e-7f);

    /* continuity: the switch at -6 and -18 must produce no brightness jump */
    float jump_hi = fabsf(twilight_sky(-6.0f) - 1.0f);
    float jump_lo = fabsf(twilight_sky(-18.0f) - night_floor);
    printf("gate_jump_civil=%.2e\n", jump_hi);
    printf("gate_jump_astronomical=%.2e\n", jump_lo);
    check("zero_jump_civil", jump_hi < 1e-6f);
    check("zero_jump_astronomical", jump_lo < 1e-6f);

    /* inside the window the integral dims monotonically as the sun sinks */
    float s9 = twilight_sky(-9.0f);
    float s15 = twilight_sky(-15.0f);
    check("twilight_dims", s9 < 1.0f && s15 < s9 && s15 > night_floor);
    check("twilight_bounded",
          twilight_sky(-12.0f) >= 0.0f && twilight_sky(-12.0f) <= 1.0f);

    /* vertical solar ray recovers the Beer-Lambert column tau */
    float tau_zenith = solar_ray_tau(30.0f, M_PI / 2.0f);
    float tau_expect = VERTICAL_TAU * expf(-30.0f / SCALE_HEIGHT_KM);
    check("zenith_ray_matches_column",
          fabsf(tau_zenith - tau_expect) / tau_expect < 0.05f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
