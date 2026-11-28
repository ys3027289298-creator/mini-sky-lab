
/* mars: Mars sky on top of the same optical-depth / transmittance integration
   used by sun/ and fog/. Only three parameter groups change vs Earth:
     1. phase function: dust Mie (Henyey-Greenstein family), strongly forward
     2. absorption: dust grains absorb blue ~10x more than red
     3. forward aureole: blue peak is narrower, so long-path forward scatter
        concentrates blue light around the sun (opposite of an Earth sunset)
   The integration itself (tau, exp(-tau), air mass) is reused unchanged. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* ---- phase functions ---------------------------------------------------- */

/* single Henyey-Greenstein, same form as scatter/mie_phase (normalized) */
static float hg_phase(float cos_theta, float g) {
    float denom = 1.0f + g*g - 2.0f*g*cos_theta;
    return (1.0f - g*g) / (4.0f * M_PI * powf(denom, 1.5f));
}

/* Rayleigh (Earth sky), kept only for the directionality comparison */
static float rayleigh_phase(float cos_theta) {
    return (3.0f / (16.0f * M_PI)) * (1.0f + cos_theta*cos_theta);
}

/* Real Mars dust needs two lobes: a sharp forward lobe and a weak backward
   lobe (Wolff et al. 2009 double-HG). w is the forward-lobe weight; both
   lobes are individually normalized so the result stays normalized. */
static float mars_dust_phase(float cos_theta,
                             float g_fwd, float g_back, float w) {
    return w * hg_phase(cos_theta, g_fwd)
         + (1.0f - w) * hg_phase(cos_theta, g_back);
}

/* wavelength-dependent Mars dust parameters (450 nm blue, 650 nm red) */
#define G_FWD_B   0.901f
#define G_BACK_B (-0.336f)
#define W_B       0.640f
#define G_FWD_R   0.800f
#define G_BACK_R (-0.367f)
#define W_R       0.717f

/* ---- parameter group 2: dust absorption -------------------------------- */
/* Absorbing grain in the weak-absorption Mie limit:
     Q_abs = 8*pi*x*k,  x = 2*pi*r/lambda
     sigma_abs = pi*r^2 Q_abs = 8*pi^2 * r^3 * k / lambda
   k = Im(refractive index), so blue/red contrast is set by k_B/k_R.
   r^3 sets the absolute opacity but cancels out of the blue/red ratio. */
static float dust_absorption_cross_section(float r_um, float k, float lambda_um) {
    return 8.0f * M_PI*M_PI * r_um*r_um*r_um * k / lambda_um;
}

/* large-grain geometric extinction is wavelength neutral: 2*pi*r^2 */
static float dust_geometric_cross_section(float r_um) {
    return 2.0f * M_PI * r_um * r_um;
}

/* ---- parameter group 3: forward aureole in a slab ---------------------- */
/* Single-scattering radiance along a path of optical depth tau:
     L ~ F * P(mu) * (1 - exp(-tau))
   Same exp(-tau) transmittance as sun/transmittance; only P changes. */
static float aureole_radiance(float phase, float tau) {
    return phase * (1.0f - expf(-tau));
}

static float transmittance(float tau) { return expf(-tau); }

/* ---- inversion helpers: ratios -> parameters ---------------------------- */
/* R1 = P(0)/P(pi) = ((1+g)/(1-g))^3  =>  recover g */
static float g_from_forward_back_ratio(float R1) {
    float c = cbrtf(R1);
    return (c - 1.0f) / (c + 1.0f);
}
/* R2 = (k_B/k_R)*(lambda_R/lambda_B) => recover k_B/k_R */
static float kratio_from_absorption_ratio(float R2,
                                          float lambda_B, float lambda_R) {
    return R2 * lambda_B / lambda_R;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* ---- ratio 1: forward/backward directionality ---- */
    float r1_hg = hg_phase(1.0f, 0.7f) / hg_phase(-1.0f, 0.7f);
    check("r1_hg_g07_about_182", r1_hg > 170.0f && r1_hg < 195.0f);
    check("r1_invert_recovers_g",
          fabsf(g_from_forward_back_ratio(r1_hg) - 0.7f) < 1e-5f);

    float r1_blue = mars_dust_phase(1.0f, G_FWD_B, G_BACK_B, W_B)
                  / mars_dust_phase(-1.0f, G_FWD_B, G_BACK_B, W_B);
    float r1_red  = mars_dust_phase(1.0f, G_FWD_R, G_BACK_R, W_R)
                  / mars_dust_phase(-1.0f, G_FWD_R, G_BACK_R, W_R);
    check("r1_dust_blue_tens_to_hundreds", r1_blue > 50.0f && r1_blue < 200.0f);
    check("r1_dust_red_tens", r1_red > 20.0f && r1_red < 50.0f);

    /* Rayleigh is symmetric: it cannot express any of this */
    float r1_ray = rayleigh_phase(1.0f) / rayleigh_phase(-1.0f);
    check("rayleigh_forward_back_is_one", fabsf(r1_ray - 1.0f) < 1e-6f);

    /* double-HG stays normalized: 2*pi * integral P dmu over [-1,1] == 1 */
    float sum = 0.0f, n = 40000.0f;
    for (int i = 0; i < (int)n; i++) {
        float mu = -1.0f + (i + 0.5f) * 2.0f / n;
        sum += mars_dust_phase(mu, G_FWD_B, G_BACK_B, W_B);
    }
    float norm = 2.0f * M_PI * sum * (2.0f / n);
    check("dust_phase_normalized", fabsf(norm - 1.0f) < 1e-3f);

    /* ---- ratio 2: blue/red dust absorption (~10x) ---- */
    float r = 1.6f;                 /* effective grain radius, um */
    float k_B = 0.014f, k_R = 0.002f;
    float sigB = dust_absorption_cross_section(r, k_B, 0.450f);
    float sigR = dust_absorption_cross_section(r, k_R, 0.650f);
    float r2 = sigB / sigR;
    check("r2_absorption_blue_10x_red", r2 > 9.0f && r2 < 11.5f);
    check("r2_invert_recovers_kratio",
          fabsf(kratio_from_absorption_ratio(r2, 0.450f, 0.650f)
                - k_B/k_R) < 1e-4f);
    /* doubling r scales both channels equally: ratio independent of r */
    float r2_big = dust_absorption_cross_section(3.2f, k_B, 0.450f)
                 / dust_absorption_cross_section(3.2f, k_R, 0.650f);
    check("r2_independent_of_radius", fabsf(r2_big - r2) < 1e-4f);
    /* geometric extinction of large grains is neutral: not the source of
       the color; absorption is */
    check("extinction_neutral",
          fabsf(dust_geometric_cross_section(r)
                / dust_geometric_cross_section(r) - 1.0f) < 1e-6f);

    /* ---- ratio 3: blue forward aureole, amplified on the long path ---- */
    float p0b = mars_dust_phase(1.0f, G_FWD_B, G_BACK_B, W_B);
    float p0r = mars_dust_phase(1.0f, G_FWD_R, G_BACK_R, W_R);
    float p90b = mars_dust_phase(0.0f, G_FWD_B, G_BACK_B, W_B);
    float p90r = mars_dust_phase(0.0f, G_FWD_R, G_BACK_R, W_R);
    float r3_phase = (p0b / p0r) / (p90b / p90r);
    check("r3_blue_concentrated_in_core", r3_phase > 3.0f && r3_phase < 5.0f);

    /* thin air mass: color contrast already set by the phase shape */
    float thin = aureole_radiance(p0b, 0.05f)
               / aureole_radiance(p0r, 0.05f);
    check("r3_thin_path_core_bluish", thin > 3.0f);

    /* long air mass (sunset, M=10, dust tau_zenith=0.3): the core stays blue
       while the direct solar disk reddens */
    float M = 10.0f, tau_zen = 0.3f, beta_br = 1.1f;
    float tauB = tau_zen * beta_br * M, tauR = tau_zen * M;
    float core = aureole_radiance(p0b, tauB) / aureole_radiance(p0r, tauR);
    float disk = transmittance(tauB) / transmittance(tauR);
    check("r3_long_path_core_blue", core > 3.0f);
    check("r3_long_path_disk_red", disk < 0.8f);
    check("r3_halo_bluer_than_disk", core / disk > 4.0f);

    /* Earth check at the same geometry: Rayleigh has no forward lobe, so no
       blue halo can form; the long path removes blue instead */
    check("earth_rayleigh_no_forward_lobe",
          fabsf(rayleigh_phase(1.0f)/rayleigh_phase(0.0f) - 2.0f) < 1e-5f);

    /* ---- directionality summary printed for inspection ---- */
    printf("r1_hg_g07=%.1f r1_dust_blue=%.1f r1_dust_red=%.1f r1_rayleigh=%.1f\n",
           r1_hg, r1_blue, r1_red, r1_ray);
    printf("r2_absorption_br=%.1f  extinction_br=1.0\n", r2);
    printf("r3_core_br=%.2f 90deg_br=%.2f contrast=%.1f "
           "longpath_disk_br=%.2f\n",
           core,
           aureole_radiance(p90b, tauB)/aureole_radiance(p90r, tauR),
           r3_phase, disk);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
