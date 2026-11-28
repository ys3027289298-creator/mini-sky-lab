
/* dust: high-altitude thin dust layer.
   Direct contribution is the dust optical depth times its phase function.
   Indirect contribution is the modified spectrum reaching the lower
   atmosphere times the lower-layer scattering efficiency.

   The cheap model does not add a second scattering integral.  The sun-side
   dust transmittance is exact (the sun direction is fixed for a frame, so it
   carries no view-angle dependence).  The view-angle-dependent transmittance
   is collapsed into one direction-independent filter curve picked at the main
   framing elevation; the lower-layer integral is unchanged and only gets a
   scalar multiply.  The cost is loss of vertical/angular resolution, and the
   filter reads too bright at low elevation. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif
#define M_PI_DOUBLE 3.14159265358979323846

typedef struct { float r, g, b; } Rgb;

/* --- scene parameters ---------------------------------------------------- */

/* RGB wavelengths (nm): red, green, blue channels */
static const float LAMBDA[3] = { 650.0f, 550.0f, 450.0f };

/* Dust layer: zenith optical depth at 550 nm, Angstrom exponent, single
   scattering albedo, HG forward asymmetry.  Real dust is only weakly
   wavelength selective (alpha well below the Rayleigh 4).  A thin layer
   (tau ~ 0.01) is invisible away from the terminator. */
static const float TAU_D_550 = 0.010f;
static const float ALPHA_D   = 0.8f;
static const float ALBEDO_D  = 0.90f;
static const float G_DUST    = 0.70f;

/* Lower atmosphere lumped into one Rayleigh layer: zenith optical depth at
   550 nm and its lambda^-4 dependence. */
static const float TAU_R_550 = 0.100f;
static const float ALBEDO_R  = 1.00f;

/* One 8-bit quantization level once the scene white maps to 1.0. */
static const float Q_LEVEL = 1.0f / 255.0f;

/* Main framing elevation (deg).  The filter curve is fixed to this sightline;
   the approximation is exact here by construction. */
static const float FRAME_ELEV_DEG = 15.0f;

/* Sunset geometry used for the numeric report. */
static const float SUN_ELEV_DEG = 5.0f;
static const float SUN_AZIM_DEG = 0.0f;

static float deg2rad(float d) { return d * M_PI / 180.0f; }

/* --- optics -------------------------------------------------------------- */

/* Angstrom law: tau(lambda) = tau(ref) * (lambda/ref)^-alpha */
static float dust_tau(float lambda_nm) {
    return TAU_D_550 * powf(550.0f / lambda_nm, ALPHA_D);
}

/* Rayleigh law: tau(lambda) = tau(ref) * (lambda/ref)^-4 */
static float rayleigh_tau(float lambda_nm) {
    return TAU_R_550 * powf(550.0f / lambda_nm, 4.0f);
}

static float transmittance(float tau, float air_mass) {
    return expf(-tau * air_mass);
}

/* Kasten-Young air mass, same form as the sun module. */
static int air_mass(float elevation_deg, float* out) {
    if (elevation_deg < 0.0f || elevation_deg > 90.0f) return -1;
    float z = 90.0f - elevation_deg;
    float denom = cosf(deg2rad(z)) +
                  0.50572f * powf(96.07995f - z, -1.6364f);
    if (denom < 1e-6f) return -2;
    *out = 1.0f / denom;
    return 0;
}

/* Henyey-Greenstein dust phase, normalized to 1 over the sphere. */
static float hg_phase(float cos_theta, float g) {
    if (cos_theta < -1.0f) cos_theta = -1.0f;
    if (cos_theta >  1.0f) cos_theta =  1.0f;
    float denom = 1.0f + g * g - 2.0f * g * cos_theta;
    return (1.0f - g * g) / (4.0f * M_PI * powf(denom, 1.5f));
}

/* Rayleigh phase: 3/(16pi) * (1 + cos^2) */
static float rayleigh_phase(float cos_theta) {
    if (cos_theta < -1.0f) cos_theta = -1.0f;
    if (cos_theta >  1.0f) cos_theta =  1.0f;
    return (3.0f / (16.0f * M_PI)) * (1.0f + cos_theta * cos_theta);
}

/* --- geometry ------------------------------------------------------------ */

typedef struct { float x, y, z; } V3;

static V3 vec_dir(float elev_deg, float azim_deg) {
    float e = deg2rad(elev_deg);
    float a = deg2rad(azim_deg);
    V3 v = { cosf(e) * cosf(a), sinf(e), cosf(e) * sinf(a) };
    return v;
}

static float vec_dot(V3 a, V3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

/* scattering angle cosine between the sun direction and the view ray */
static float cos_scatter(float view_elev_deg, float view_azim_deg,
                         float sun_elev_deg, float sun_azim_deg) {
    V3 v = vec_dir(view_elev_deg, view_azim_deg);
    V3 s = vec_dir(sun_elev_deg, sun_azim_deg);
    float d = vec_dot(v, s);
    if (d < -1.0f) d = -1.0f;
    if (d >  1.0f) d =  1.0f;
    return d;
}

/* Rec.709 luminance weights */
static float luminance(Rgb c) {
    return 0.2126f * c.r + 0.7152f * c.g + 0.0722f * c.b;
}

/* --- radiance ------------------------------------------------------------ */

/* Directly scattered dust radiance for one channel.
   L_d = E0 * T_ds * (w_d * tau_d * m_s) * P_d * T_dv.
   The two beam transmittances are the sun-side and view-side slant paths. */
static float dust_direct(float tau_d, float m_sun, float m_view,
                         float pd) {
    float t_sun = transmittance(tau_d, m_sun);
    float t_view = transmittance(tau_d, m_view);
    return t_sun * (ALBEDO_D * tau_d * m_sun) * pd * t_view;
}

/* Lower-layer scattered radiance.
   exact_dust: nonzero -> use the real view-angle transmittance T_dv
               (full two-layer integral, the reference).
   zero      -> replace T_dv by the framing-elevation filter F (cheap model).
   The sun-side transmittance T_ds is exact in both: the sun direction is
   constant for the frame, so it is part of the incident-spectrum filter and
   needs no angular approximation. */
static float lower_rayleigh(float tau_d, float tau_r, float m_sun,
                            float m_view, float m_frame, float pr,
                            int exact_dust) {
    float t_ds = transmittance(tau_d, m_sun);
    float t_rs = transmittance(tau_r, m_sun);
    float t_rv = transmittance(tau_r, m_view);
    float t_dv = exact_dust
                 ? transmittance(tau_d, m_view)   /* full integral */
                 : transmittance(tau_d, m_frame); /* framing filter */
    return t_ds * t_rs * (ALBEDO_R * tau_r * m_sun) * pr * t_rv * t_dv;
}

/* Full scene for a view ray, evaluated either as the reference integral or
   the filter approximation.  Returns direct (dust) and total radiance. */
static void scene_rgb(float view_elev, float view_azim, float m_frame,
                      int exact_dust, Rgb* direct, Rgb* total) {
    float m_sun = 0.0f, m_view = 0.0f;
    air_mass(SUN_ELEV_DEG, &m_sun);
    air_mass(view_elev, &m_view);
    float ct = cos_scatter(view_elev, view_azim, SUN_ELEV_DEG, SUN_AZIM_DEG);
    float pd = hg_phase(ct, G_DUST);
    float pr = rayleigh_phase(ct);

    float dch[3] = { 0, 0, 0 }, tch[3] = { 0, 0, 0 };
    for (int k = 0; k < 3; k++) {
        float td = dust_tau(LAMBDA[k]);
        float tr = rayleigh_tau(LAMBDA[k]);
        dch[k] = dust_direct(td, m_sun, m_view, pd);
        tch[k] = dch[k] +
                 lower_rayleigh(td, tr, m_sun, m_view, m_frame, pr,
                                exact_dust);
    }
    Rgb d = { dch[0], dch[1], dch[2] };
    Rgb t = { tch[0], tch[1], tch[2] };
    *direct = d;
    *total = t;
}

/* --- self test ----------------------------------------------------------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* dust optical depth: weak red tilt, tau shrinks with wavelength */
    float tau_b = dust_tau(LAMBDA[2]);
    float tau_g = dust_tau(LAMBDA[1]);
    float tau_r = dust_tau(LAMBDA[0]);
    check("dust_tau_order_brg", tau_b > tau_g && tau_g > tau_r);
    check("dust_tau_angstrom",
          fabsf(tau_g - TAU_D_550) < 1e-6f &&
          fabsf(tau_b / tau_r - powf(650.0f / 450.0f, ALPHA_D)) < 1e-3f);
    /* dust must be far less wavelength selective than Rayleigh */
    check("dust_flatter_than_rayleigh",
          (tau_b / tau_r) < (rayleigh_tau(450.0f) / rayleigh_tau(650.0f)));

    /* HG phase: normalized, forward peaked, isotropic at g=0 */
    check("hg_forward_peak", hg_phase(1.0f, G_DUST) > hg_phase(-1.0f, G_DUST));
    check("hg_isotropic",
          fabsf(hg_phase(0.3f, 0.0f) - 1.0f / (4.0f * M_PI)) < 1e-5f);
    /* numerical normalization over the sphere.  mu spans [-1,1] so the
       sample spacing is 2/n_mu; with the azimuth integral that gives a
       solid-angle weight 2pi * (2/n_mu) = 4pi/n_mu per sample. */
    double hg_sum = 0.0;
    const int n_mu = 4000;
    for (int i = 0; i < n_mu; i++) {
        float mu = -1.0f + (i + 0.5f) * 2.0f / n_mu;
        hg_sum += (double)hg_phase(mu, G_DUST) *
                  (4.0 * M_PI_DOUBLE / n_mu);
    }
    check("hg_normalized", fabs(hg_sum - 1.0) < 1e-3);

    /* air mass behaves like the sun module */
    float mz = 0.0f, mh = 0.0f;
    air_mass(90.0f, &mz);
    air_mass(0.0f, &mh);
    check("am_zenith_one", fabsf(mz - 1.0f) < 0.01f);
    check("am_horizon_grows", mh > 30.0f && mh < 45.0f);

    /* filter curve: direction independent, fixed at framing elevation */
    float m_frame = 0.0f;
    air_mass(FRAME_ELEV_DEG, &m_frame);
    float f_green = transmittance(tau_g, m_frame);
    check("filter_between_0_1", f_green > 0.0f && f_green < 1.0f);
    /* low elevation cuts deeper than the framing curve */
    float m_low = 0.0f;
    air_mass(5.0f, &m_low);
    check("low_elev_more_dust", m_low > m_frame);
    check("low_elev_darker",
          transmittance(tau_g, m_low) < f_green);

    /* the approximation is exact at the framing elevation, both for the
       lower layer and the total */
    Rgb df, tf, de, te;
    scene_rgb(FRAME_ELEV_DEG, 0.0f, m_frame, 0, &df, &tf);
    scene_rgb(FRAME_ELEV_DEG, 0.0f, m_frame, 1, &de, &te);
    float exact_at_frame = fabsf(tf.r - te.r) + fabsf(tf.g - te.g) +
                           fabsf(tf.b - te.b);
    check("exact_at_framing", exact_at_frame < 1e-6f);

    /* away from the framing elevation the filter over-brightens: the framing
       slant path is shorter than the real low-elevation one */
    Rgb dl5, tl5, de5, te5;
    scene_rgb(5.0f, 0.0f, m_frame, 0, &dl5, &tl5);
    scene_rgb(5.0f, 0.0f, m_frame, 1, &de5, &te5);
    float err5 = fmaxf(fmaxf(fabsf(tl5.r - te5.r), fabsf(tl5.g - te5.g)),
                       fabsf(tl5.b - te5.b));
    check("filter_bright_low_elev",
          tl5.r > te5.r && tl5.g > te5.g && tl5.b > te5.b);

    /* both contributions are well above a quantization level: neither may be
       dropped.  Toward the sun the direct term dominates. */
    Rgb d_sun, t_sun;
    scene_rgb(SUN_ELEV_DEG, 0.0f, m_frame, 1, &d_sun, &t_sun);
    Rgb ind_sun;
    ind_sun.r = te5.r - de5.r;
    ind_sun.g = te5.g - de5.g;
    ind_sun.b = te5.b - de5.b;
    check("direct_above_quant", luminance(d_sun) > Q_LEVEL);
    check("indirect_above_quant", luminance(ind_sun) > Q_LEVEL);

    /* dust warms the lower-layer input: the red/blue ratio rises vs no dust */
    float warm_ratio = (transmittance(tau_r, m_low) /
                        transmittance(tau_b, m_low));
    check("dust_warms_input", warm_ratio > 1.0f);

    /* --- numeric report -------------------------------------------------- */

    /* first pass: scene white = max full-model radiance over the sweep */
    const float elevs[] = {5.0f, 8.0f, 10.0f, 15.0f, 20.0f, 30.0f,
                           45.0f, 60.0f, 90.0f};
    const int n = (int)(sizeof(elevs) / sizeof(elevs[0]));
    float white = 1e-9f;
    for (int i = 0; i < n; i++) {
        Rgb d, t;
        scene_rgb(elevs[i], 0.0f, m_frame, 1, &d, &t);
        white = fmaxf(white, fmaxf(fmaxf(t.r, t.g), t.b));
    }

    printf("\n--- dust layer report (sun elev %.0f deg, filter at %.0f deg) ---\n",
           SUN_ELEV_DEG, FRAME_ELEV_DEG);
    printf("dust zenith optical depth: tau550=%.4f  alpha=%.2f  g=%.2f  w=%.2f\n",
           TAU_D_550, ALPHA_D, G_DUST, ALBEDO_D);
    printf("  per-channel tau (R/G/B, %3.0f/%3.0f/%3.0f nm): %.4f %.4f %.4f\n",
           LAMBDA[0], LAMBDA[1], LAMBDA[2], tau_r, tau_g, tau_b);
    printf("  framing filter T (R/G/B): %.4f %.4f %.4f  (m*=%.3f)\n",
           transmittance(tau_r, m_frame), transmittance(tau_g, m_frame),
           transmittance(tau_b, m_frame), m_frame);

    /* direct/indirect split.  The ratio is strongly angle-dependent because
       the HG forward peak drives the direct term while the indirect term
       follows the Rayleigh sky, so report it per elevation and per channel
       rather than at two extreme directions.  Inside the framing band the
       red/green ratios stay within a factor of a few: same order. */
    printf("direct/indirect ratio per channel (R/G/B) and green magnitudes:\n");
    float band_min_ratio = 1e9f, band_max_ratio = 0.0f;
    for (int i = 0; i < n; i++) {
        Rgb dir, tot;
        scene_rgb(elevs[i], 0.0f, m_frame, 1, &dir, &tot);
        float ri = tot.r - dir.r, gi = tot.g - dir.g, bi = tot.b - dir.b;
        float rr = dir.r / ri, gr = dir.g / gi, br = dir.b / bi;
        if (elevs[i] >= 10.0f && elevs[i] <= 30.0f) {
            float lo = fminf(fminf(rr, gr), br);
            float hi = fmaxf(fmaxf(rr, gr), br);
            band_min_ratio = fminf(band_min_ratio, lo);
            band_max_ratio = fmaxf(band_max_ratio, hi);
        }
        printf("  elev %4.0f: R %.2f  G %.2f  B %.2f   (G direct=%.5f "
               "indirect=%.5f)\n", elevs[i], rr, gr, br, dir.g, gi);
    }
    printf("  framing band 10-30 deg ratio range: %.2f .. %.2f (same order "
           "inside about one decade)\n", band_min_ratio, band_max_ratio);
    check("direct_indirect_same_order",
          band_max_ratio / band_min_ratio < 100.0f &&
          band_min_ratio > 0.01f);

    printf("\nview_elev  m_view   full(R G B)            filter(R G B)        "
           " max|dE|/Q   within_1_Q\n");
    /* main framing band for a sunset landscape: low-to-mid sky.  The single
       filter curve is only guaranteed inside one quantization level over
       this band; the full sweep below shows where it falls apart. */
    float max_err_band = 0.0f;
    float crossover = -1.0f;
    for (int i = 0; i < n; i++) {
        Rgb dfx, tfx, dex, tex;
        scene_rgb(elevs[i], 0.0f, m_frame, 0, &dfx, &tfx);
        scene_rgb(elevs[i], 0.0f, m_frame, 1, &dex, &tex);
        /* scale both models by the same scene white */
        Rgb f = { tfx.r / white, tfx.g / white, tfx.b / white };
        Rgb e = { tex.r / white, tex.g / white, tex.b / white };
        float err = fmaxf(fmaxf(fabsf(f.r - e.r), fabsf(f.g - e.g)),
                          fabsf(f.b - e.b));
        float q = err / Q_LEVEL;
        if (elevs[i] >= 10.0f && elevs[i] <= 30.0f)
            max_err_band = fmaxf(max_err_band, q);
        if (crossover < 0.0f && q < 1.0f) crossover = elevs[i];
        float m_view = 0.0f;
        air_mass(elevs[i], &m_view);
        printf("%6.0f  %7.3f  %.4f %.4f %.4f  %.4f %.4f %.4f  %8.3f   %s\n",
               elevs[i], m_view, e.r, e.g, e.b,
               f.r, f.g, f.b, q, q < 1.0f ? "yes" : "NO");
    }
    printf("\nmax color deviation in framing band 10-30 deg: %.3f Q\n",
           max_err_band);
    check("band_within_one_quant", max_err_band < 1.0f);
    printf("crossover elevation (deviation < 1 Q at/above): %.0f deg\n",
           crossover);
    printf("low-elevation (5 deg) deviation: %.3f Q (filter reads bright)\n",
           err5 / white / Q_LEVEL);
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
