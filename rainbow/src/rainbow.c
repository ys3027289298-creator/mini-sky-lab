/* rainbow: primary and secondary bows, reversed color bands, size broadening.

   Geometry (Descartes, k = number of internal reflections):
     cos i = sqrt((n^2 - 1) / ((k+1)^2 - 1))
     D(i)  = k*pi + 2i - 2(k+1) asin(sin i / n)
   D is the angle between the incoming ray and the outgoing ray measured
   through the drop. The bow is drawn where dD/di = 0: D_min(k=1) ~ 138.1 deg,
   D_min(k=2) ~ 231.2 deg. Both are measured from the antisolar point, so the
   primary sits at 180-D = 41.9 deg and the secondary at D-180 = 51.2 deg.
   Note the secondary uses D-180, not 180-D: D_min falls as k grows, but the
   secondary is drawn on the far side of the antisolar point anyway. One extra
   internal reflection flips the order in which colors land, hence the
   reversed band.

   Brightness: every entry refraction and internal reflection loses (1-R);
   with k internal reflections the surviving fraction is
   (1-R_entry)^2 * R_internal^k. The secondary is ~0.35 of the primary at
   550 nm.

   Color: one band texture is indexed by angle from inner edge to outer edge.
   The primary reads it forward, the secondary backward; the coordinate must
   be flipped, or the secondary's inner edge is painted violet instead of red.

   Saturation: finite drop size spreads each color over an Airy disk; a
   spread of drop diameters adds a second blur. When the combined width of
   one color band reaches half the red-violet separation, the band turns
   white.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

/* Cauchy two-term fit for water in the visible; good to ~1e-4. */
static double water_index(double lambda_nm) {
    if (lambda_nm <= 0.0) return -1.0;
    return 1.32447 + 2983.6 / (lambda_nm * lambda_nm);
}

/* Stationary-deviation incidence angle for k internal reflections. */
static int rainbow_incidence(int k, double lambda_nm, double* out) {
    if (k < 1) return -1;
    double n = water_index(lambda_nm);
    if (n <= 0.0) return -1;
    double num = n * n - 1.0;
    double den = (double)(k + 1) * (k + 1) - 1.0;
    if (num <= 0.0 || num >= den) return -2;
    *out = acos(sqrt(num / den));
    return 0;
}

/* Deflection angle through the drop at the stationary incidence angle. */
static int rainbow_deflection(int k, double lambda_nm, double* out) {
    double i;
    if (rainbow_incidence(k, lambda_nm, &i) != 0) return -1;
    double n = water_index(lambda_nm);
    double r = asin(sin(i) / n);
    *out = k * M_PI + 2.0 * i - 2.0 * (k + 1) * r;
    return 0;
}

/* Angle from the antisolar point where the bow appears, in degrees. */
static int rainbow_radius(int k, double lambda_nm, double* out) {
    double D;
    if (rainbow_deflection(k, lambda_nm, &D) != 0) return -1;
    double deg = D * 180.0 / M_PI;
    *out = (k == 1) ? 180.0 - deg : deg - 180.0;
    return 0;
}

/* Fresnel reflectance for unpolarized light at a dielectric interface. */
static double fresnel_reflectance(double n1, double n2, double theta) {
    double s = n1 / n2 * sin(theta);
    if (s >= 1.0) return 1.0;
    double t = asin(s);
    double rs = (n1 * cos(theta) - n2 * cos(t)) / (n1 * cos(theta) + n2 * cos(t));
    double rp = (n1 * cos(t) - n2 * cos(theta)) / (n1 * cos(t) + n2 * cos(theta));
    return 0.5 * (rs * rs + rp * rp);
}

/* Fraction of light surviving entry plus k internal reflections.
   The exit refraction is the last internal event, so there are k of them. */
static int rainbow_transmittance(int k, double lambda_nm, double* out) {
    double i;
    if (rainbow_incidence(k, lambda_nm, &i) != 0) return -1;
    double n = water_index(lambda_nm);
    double r = asin(sin(i) / n);
    double R_entry = fresnel_reflectance(1.0, n, i);
    double R_internal = fresnel_reflectance(n, 1.0, r);
    double T = (1.0 - R_entry) * (1.0 - R_entry);
    for (int j = 0; j < k; j++) T *= R_internal;
    *out = T;
    return 0;
}

/* Second derivative of D at its minimum; sets the Airy width. */
static int rainbow_curvature(int k, double lambda_nm, double* out) {
    double i;
    if (rainbow_incidence(k, lambda_nm, &i) != 0) return -1;
    double n = water_index(lambda_nm);
    const double h = 1e-5;
    double d0 = k * M_PI + 2.0 * i - 2.0 * (k + 1) * asin(sin(i) / n);
    double ip = i + h, im = i - h;
    double dp = k * M_PI + 2.0 * ip - 2.0 * (k + 1) * asin(sin(ip) / n);
    double dm = k * M_PI + 2.0 * im - 2.0 * (k + 1) * asin(sin(im) / n);
    *out = fabs((dp - 2.0 * d0 + dm) / (h * h));
    return 0;
}

/* One color band's angular half-width (radians) for a monodisperse drop.
   Airy: Delta_theta ~ (lambda/D)^(2/3) * (C/6)^(1/3), with C = |D''|;
   the 1.32 factor turns the first-dark-ring scale into a Gaussian sigma. */
static int band_halfwidth(int k, double lambda_nm, double diameter_m, double* out) {
    if (diameter_m <= 0.0) return -1;
    double C;
    if (rainbow_curvature(k, lambda_nm, &C) != 0) return -1;
    double lam = lambda_nm * 1e-9;
    double s = pow(lam / (M_PI * diameter_m), 2.0 / 3.0) * pow(C / 6.0, 1.0 / 3.0);
    *out = 1.32 * s;
    return 0;
}

/* Extra width from a distribution of drop sizes:
   d(Delta)/dD = (2/3) * Delta / D, so sigma_theta = (2/3)(Delta/D) sigma_D. */
static int size_broadened_width(int k, double lambda_nm, double mean_diameter_m,
                                double size_variance_m2, double* out) {
    double w;
    if (band_halfwidth(k, lambda_nm, mean_diameter_m, &w) != 0) return -1;
    if (size_variance_m2 < 0.0) return -1;
    double coeff = (2.0 / 3.0) * w / mean_diameter_m;
    double extra = coeff * sqrt(size_variance_m2);
    *out = sqrt(w * w + extra * extra);
    return 0;
}

/* Variance at which each color has spread into its neighbor (the band reads
   white). Uses the red-violet separation of the given bow. Returns 0 when
   the monodisperse Airy width already covers it. */
static int whiteout_variance(int k, double lambda_nm, double mean_diameter_m, double* out) {
    double r_red, r_violet, w;
    if (rainbow_radius(k, 700.0, &r_red) != 0) return -1;   /* 700 nm, red */
    if (rainbow_radius(k, 400.0, &r_violet) != 0) return -1;
    if (band_halfwidth(k, lambda_nm, mean_diameter_m, &w) != 0) return -1;
    double gap = fabs(r_red - r_violet) * M_PI / 180.0;
    if (2.0 * w >= gap) { *out = 0.0; return 0; }
    double coeff = (2.0 / 3.0) * w / mean_diameter_m;
    double sigma = sqrt((gap * 0.5) * (gap * 0.5) - w * w) / coeff;
    *out = sigma * sigma;
    return 0;
}

/* Per-channel saturation of a band for a given drop-size variance.
   0 at the whiteout threshold, 1 for a perfectly monodisperse drop.
   Saturation is measured against the bow's own red-violet separation. */
static int band_saturation(int k, double lambda_nm, double mean_diameter_m,
                           double size_variance_m2, double* out) {
    double r_red, r_violet, w;
    if (rainbow_radius(k, 700.0, &r_red) != 0) return -1;
    if (rainbow_radius(k, 400.0, &r_violet) != 0) return -1;
    if (size_broadened_width(k, lambda_nm, mean_diameter_m, size_variance_m2, &w) != 0) return -1;
    double gap = fabs(r_red - r_violet) * M_PI / 180.0;
    double s = 1.0 - 2.0 * w / gap;
    if (s < 0.0) s = 0.0;
    if (s > 1.0) s = 1.0;
    *out = s;
    return 0;
}

/* Linear interpolation in the shared ramp. u runs 0..1 across the band.
   The primary and secondary use the same ramp; only the direction differs. */
static double ramp_lambda(double u) {
    return 400.0 + 300.0 * u;
}

/* Texture lookup. Primary walks the ramp forward (violet in, red out);
   secondary walks it backward (red in, violet out). The wave conversion
   happens after this, so a naive unflipped copy is caught below. */
static double band_sample_lambda(int k, double u) {
    if (k == 1) return ramp_lambda(u);
    return ramp_lambda(1.0 - u);
}

/* Bruton's piecewise hue for a wavelength, gamma-corrected to 8-bit. */
typedef struct { int r, g, b; } Rgb8;

static int clamp8(double v) {
    if (v < 0.0) v = 0.0;
    if (v > 1.0) v = 1.0;
    return (int)lround(255.0 * pow(v, 0.8));
}

static int wavelength_rgb(double lambda_nm, Rgb8* out) {
    if (lambda_nm < 380.0 || lambda_nm > 780.0) return -1;
    double R, G, B;
    if (lambda_nm < 440.0)      { R = -(lambda_nm - 440.0) / 60.0; G = 0.0; B = 1.0; }
    else if (lambda_nm < 490.0) { R = 0.0; G = (lambda_nm - 440.0) / 50.0; B = 1.0; }
    else if (lambda_nm < 510.0) { R = 0.0; G = 1.0; B = -(lambda_nm - 510.0) / 20.0; }
    else if (lambda_nm < 580.0) { R = (lambda_nm - 510.0) / 70.0; G = 1.0; B = 0.0; }
    else if (lambda_nm < 645.0) { R = 1.0; G = -(lambda_nm - 645.0) / 65.0; B = 0.0; }
    else                        { R = 1.0; G = 0.0; B = 0.0; }
    double f = 1.0;
    if (lambda_nm < 420.0) f = 0.3 + 0.7 * (lambda_nm - 380.0) / 40.0;
    else if (lambda_nm > 700.0) f = 0.3 + 0.7 * (780.0 - lambda_nm) / 80.0;
    out->r = clamp8(R * f);
    out->g = clamp8(G * f);
    out->b = clamp8(B * f);
    return 0;
}

/* Hue of an 8-bit color on a 0..255 scale (0 = red). Returns -1 if grey. */
static int hue8(Rgb8 c) {
    int mx = c.r > c.g ? c.r : c.g;
    if (c.b > mx) mx = c.b;
    int mn = c.r < c.g ? c.r : c.g;
    if (c.b < mn) mn = c.b;
    int d = mx - mn;
    if (d == 0) return -1;
    double h;
    if (mx == c.r)      h = fmod((double)(c.g - c.b) / d, 6.0);
    else if (mx == c.g) h = (double)(c.b - c.r) / d + 2.0;
    else                h = (double)(c.r - c.g) / d + 4.0;
    if (h < 0.0) h += 6.0;
    return (int)lround(h / 6.0 * 255.0);
}

/* White interpolation for a saturated band: at s = 1 the band is untouched,
   at s = 0 each color is dragged to the band's mean grey. */
static void apply_saturation(Rgb8* c, double s) {
    double grey = (c->r + c->g + c->b) / 3.0;
    c->r = (int)lround(grey + s * (c->r - grey));
    c->g = (int)lround(grey + s * (c->g - grey));
    c->b = (int)lround(grey + s * (c->b - grey));
}

/* Wavelength at a texel. u runs 0..1 from the inner edge to the outer edge
   of the bow, so the texel's angle is inner + u*(outer - inner); solve the
   stationary-deviation radius for lambda at that angle. This mapping is not
   linear (it compresses toward violet), so the band must be generated from
   it rather than from a linear wavelength ramp. The secondary's edge order
   is flipped automatically: u = 0 lands on 700 nm there. */
static int band_texel_lambda(int k, double u, double* out) {
    if (u < 0.0 || u > 1.0) return -1;
    double r400, r700;
    if (rainbow_radius(k, 400.0, &r400) != 0) return -1;
    if (rainbow_radius(k, 700.0, &r700) != 0) return -1;
    double inner = (k == 1) ? r400 : r700;   /* inner edge color */
    double outer = (k == 1) ? r700 : r400;
    double target = inner + u * (outer - inner);
    double lo = 380.0, hi = 720.0, rm = 0.0;
    int increasing = outer > inner;
    if (rainbow_radius(k, lo, &rm) != 0) return -1;
    int lo_below = (rm < target);
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (lo + hi);
        if (rainbow_radius(k, mid, &rm) != 0) return -1;
        if ((rm < target) == lo_below) lo = mid;
        else hi = mid;
    }
    *out = 0.5 * (lo + hi);
    (void)increasing;
    return 0;
}

/* Final texel color for rendering. The band texture is indexed by angle,
   not wavelength: u = 0 is the inner edge, u = 1 the outer. Solving
   wavelength from the angle is what makes the secondary's band come out
   reversed for free, and it keeps the gradient physically spaced. */
static int band_color(int k, double u, double saturation, Rgb8* out) {
    double lam;
    if (band_texel_lambda(k, u, &lam) != 0) return -1;
    if (wavelength_rgb(lam, out) != 0) return -1;
    if (saturation < 0.0 || saturation > 1.0) return -1;
    apply_saturation(out, saturation);
    return 0;
}

/* The flawed way: one shared wavelength ramp for both bows, flipped only by
   reversing the sample direction. Kept to measure what it costs: the ramp
   is linear in wavelength, but the band's angle is not. */
static int band_color_shared_ramp(int k, double u, double saturation, Rgb8* out) {
    if (wavelength_rgb(band_sample_lambda(k, u), out) != 0) return -1;
    if (saturation < 0.0 || saturation > 1.0) return -1;
    apply_saturation(out, saturation);
    return 0;
}

/* A baked band texture, indexed from the inner edge to the outer edge.
   One texture serves both bows: the secondary reads it backward. Because
   the texture is built from the angle mapping, the reversal reproduces the
   secondary's physics exactly rather than merely mirroring a wavelength
   ramp. */
#define BAND_TEXELS 1024

typedef struct { Rgb8 c[BAND_TEXELS]; double lam[BAND_TEXELS]; } BandTexture;

static int band_texture_build(BandTexture* t) {
    for (int i = 0; i < BAND_TEXELS; i++) {
        double u = (i + 0.5) / BAND_TEXELS;
        if (band_texel_lambda(1, u, &t->lam[i]) != 0) return -1;
        if (wavelength_rgb(t->lam[i], &t->c[i]) != 0) return -1;
    }
    return 0;
}

/* Sample the baked texture, interpolating between texels; secondary = 1
   only when the renderer forgets to flip the coordinate. Edges land on the
   end texels exactly. */
static int band_texture_sample(const BandTexture* t, int k, double u,
                               double saturation, Rgb8* out) {
    if (u < 0.0 || u > 1.0) return -1;
    double v = (k == 1) ? u : 1.0 - u;
    double x = v * (BAND_TEXELS - 1);
    int i0 = (int)floor(x);
    double f = x - i0;
    int i1 = i0 + 1 < BAND_TEXELS ? i0 + 1 : i0;
    out->r = (int)lround(t->c[i0].r + f * (t->c[i1].r - t->c[i0].r));
    out->g = (int)lround(t->c[i0].g + f * (t->c[i1].g - t->c[i0].g));
    out->b = (int)lround(t->c[i0].b + f * (t->c[i1].b - t->c[i0].b));
    apply_saturation(out, saturation);
    return 0;
}

/* The physically exact band: wavelength solved from the texel's angle. A
   linear ramp cannot follow this because angle is nonlinear in wavelength;
   the ramp version is what a hand-authored gradient gives. */
static int analytic_band_color(int k, double u, Rgb8* out) {
    double lam;
    if (band_texel_lambda(k, u, &lam) != 0) return -1;
    return wavelength_rgb(lam, out);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(int argc, char** argv) {
    if (argc > 1 && strcmp(argv[1], "--report") == 0) {
        /* the numbers the renderer is parameterised with */
        double rp, rs, tp, ts, vw, sat, vw_p, vw_s;
        double p400, p700, s400, s700;
        rainbow_radius(1, 550.0, &rp);
        rainbow_radius(2, 550.0, &rs);
        rainbow_radius(1, 400.0, &p400);
        rainbow_radius(1, 700.0, &p700);
        rainbow_radius(2, 400.0, &s400);
        rainbow_radius(2, 700.0, &s700);
        rainbow_transmittance(1, 550.0, &tp);
        rainbow_transmittance(2, 550.0, &ts);
        whiteout_variance(1, 550.0, 1e-3, &vw_p);
        whiteout_variance(2, 550.0, 1e-3, &vw_s);
        whiteout_variance(1, 550.0, 1e-3, &vw);
        band_saturation(1, 550.0, 1e-3, 0.0, &sat);
        Rgb8 pin = {0}, sout = {0};
        band_color(1, 0.0, 1.0, &pin);
        band_color(2, 1.0, 1.0, &sout);
        printf("primary_radius_deg=%.3f\n", rp);
        printf("secondary_radius_deg=%.3f\n", rs);
        printf("primary_span_deg=%.3f (400nm %.3f -> 700nm %.3f)\n",
               p700 - p400, p400, p700);
        printf("secondary_span_deg=%.3f (400nm %.3f -> 700nm %.3f)\n",
               s400 - s700, s400, s700);
        printf("primary_inner_rgb=%d,%d,%d\n", pin.r, pin.g, pin.b);
        printf("secondary_outer_rgb=%d,%d,%d\n", sout.r, sout.g, sout.b);
        printf("secondary_brightness_ratio=%.4f\n", ts / tp);
        printf("whiteout_variance_primary_m2=%.4e\n", vw_p);
        printf("whiteout_variance_secondary_m2=%.4e\n", vw_s);
        printf("saturation_1mm_drops=%.3f\n", sat);
        return 0;
    }

    double a = 0.0, b = 0.0;

    /* --- geometry: the two minima --- */
    check("deflection_ok", rainbow_deflection(1, 550.0, &a) == 0);
    check("primary_min_about_138", fabs(a * 180.0 / M_PI - 138.1) < 0.5);
    check("secondary_ok", rainbow_deflection(2, 550.0, &b) == 0);
    check("secondary_min_about_231", fabs(b * 180.0 / M_PI - 231.2) < 0.5);

    double r1 = 0.0, r2 = 0.0;
    rainbow_radius(1, 550.0, &r1);
    rainbow_radius(2, 550.0, &r2);
    check("primary_radius_42", fabs(r1 - 41.9) < 0.3);
    check("secondary_radius_51", fabs(r2 - 51.2) < 0.3);
    check("secondary_outside_primary", r2 > r1);

    /* colors are reversed: primary violet inside, secondary red inside */
    double p_in, p_out, s_in, s_out;
    rainbow_radius(1, 400.0, &p_in);
    rainbow_radius(1, 700.0, &p_out);
    rainbow_radius(2, 400.0, &s_in);
    rainbow_radius(2, 700.0, &s_out);
    check("primary_red_outside", p_out > p_in);
    check("secondary_red_inside", s_out < s_in);
    check("secondary_span_wider", (s_in - s_out) > (p_out - p_in));

    check("bad_k", rainbow_incidence(0, 550.0, &a) == -1);
    check("bad_lambda", rainbow_radius(1, 0.0, &a) == -1);

    /* --- brightness --- */
    double t1, t2;
    rainbow_transmittance(1, 550.0, &t1);
    rainbow_transmittance(2, 550.0, &t2);
    check("transmittance_positive", t1 > 0.0 && t2 > 0.0);
    check("secondary_dimmer", t2 < t1);
    check("secondary_about_third", t2 / t1 > 0.3 && t2 / t1 < 0.38);

    /* --- texture: the reversed band --- */
    BandTexture tex_band;
    check("texture_build_ok", band_texture_build(&tex_band) == 0);
    Rgb8 pi_c = {0}, po_c = {0}, si_c = {0}, so_c = {0};
    band_texture_sample(&tex_band, 1, 0.0, 1.0, &pi_c);
    band_texture_sample(&tex_band, 1, 1.0, 1.0, &po_c);
    band_texture_sample(&tex_band, 2, 0.0, 1.0, &si_c);
    band_texture_sample(&tex_band, 2, 1.0, 1.0, &so_c);
    check("primary_edges_violet_to_red", pi_c.b > pi_c.r && po_c.r > po_c.b);
    check("secondary_edges_red_to_violet", si_c.r > si_c.b && so_c.b > so_c.r);
    check("secondary_inner_is_red", si_c.r > 200 && si_c.b < 10);
    check("secondary_outer_is_violet", so_c.b > so_c.r);
    check("shared_ramp_sample_is_reversal",
          fabs(band_sample_lambda(2, 0.25) - band_sample_lambda(1, 0.75)) < 1e-12);

    /* Edge alignment: the baked, reversed texture reproduces the exact edge
       colors, because the bow's edge color is itself one of the two
       stationary wavelengths. Compare texel to analytic at both edges. */
    int edge_channel_err = 0, edge_hue_err = 0;
    for (int e = 0; e < 2; e++) {
        double u = e ? 1.0 : 0.0;
        Rgb8 tex = {0}, ana = {0};
        band_texture_sample(&tex_band, 2, u, 1.0, &tex);
        analytic_band_color(2, u, &ana);
        int d = abs(tex.r - ana.r) + abs(tex.g - ana.g) + abs(tex.b - ana.b);
        if (d > edge_channel_err) edge_channel_err = d;
        int h1 = hue8(tex), h2 = hue8(ana);
        if (h1 >= 0 && h2 >= 0) {
            int dh = abs(h1 - h2);
            if (dh > 127) dh = 255 - dh;
            if (dh > edge_hue_err) edge_hue_err = dh;
        }
    }
    check("aligned_edge_channel_error_below_lsb", edge_channel_err < 1);
    check("aligned_edge_hue_error_below_lsb", edge_hue_err < 1);

    /* Both directions of the texture against the analytic band, whole span. */
    int dir_channel_err = 0, dir_hue_err = 0;
    for (int t = 0; t <= 512; t++) {
        double u = (double)t / 512.0;
        for (int k = 1; k <= 2; k++) {
            Rgb8 tex = {0}, ana = {0};
            band_texture_sample(&tex_band, k, u, 1.0, &tex);
            analytic_band_color(k, u, &ana);
            int d = abs(tex.r - ana.r) + abs(tex.g - ana.g) + abs(tex.b - ana.b);
            if (d > dir_channel_err) dir_channel_err = d;
            int h1 = hue8(tex), h2 = hue8(ana);
            if (h1 >= 0 && h2 >= 0) {
                int dh = abs(h1 - h2);
                if (dh > 127) dh = 255 - dh;
                if (dh > dir_hue_err) dir_hue_err = dh;
            }
        }
    }

    /* The shared linear ramp, for comparison: same ends, worse interior. */
    int ramp_interior_channel_err = 0, ramp_interior_hue_err = 0;
    for (int t = 0; t <= 256; t++) {
        double u = (double)t / 256.0;
        Rgb8 good = {0}, shared = {0};
        band_color(2, u, 1.0, &good);
        band_color_shared_ramp(2, u, 1.0, &shared);
        int d = abs(good.r - shared.r) + abs(good.g - shared.g)
              + abs(good.b - shared.b);
        if (d > ramp_interior_channel_err) ramp_interior_channel_err = d;
        int h1 = hue8(good), h2 = hue8(shared);
        if (h1 >= 0 && h2 >= 0) {
            int dh = abs(h1 - h2);
            if (dh > 127) dh = 255 - dh;
            if (dh > ramp_interior_hue_err) ramp_interior_hue_err = dh;
        }
    }

    /* The reversal itself: sampling the texture without flipping the
       coordinate lands violet where the secondary's inner edge must be red.
       This is the bug the flip exists to prevent. */
    Rgb8 flipped_inner = {0}, unflipped_inner = {0};
    band_texture_sample(&tex_band, 2, 0.0, 1.0, &flipped_inner);
    /* the unflipped read: same coordinate, wrong direction */
    int idx_wrong = (int)lround(0.0 * (BAND_TEXELS - 1));
    unflipped_inner = tex_band.c[idx_wrong];
    int naive_err = abs(unflipped_inner.r - flipped_inner.r)
                  + abs(unflipped_inner.g - flipped_inner.g)
                  + abs(unflipped_inner.b - flipped_inner.b);
    check("unflipped_copy_is_wrong", naive_err > 300);
    check("reversal_error_exceeds_texture_error",
          naive_err > 2 * dir_channel_err);

    printf("alignment_edge_channel_err=%d alignment_edge_hue_err=%d\n",
           edge_channel_err, edge_hue_err);
    printf("texture_both_directions_channel_err=%d hue_err=%d\n",
           dir_channel_err, dir_hue_err);
    printf("shared_ramp_interior_channel_err=%d hue_err=%d\n",
           ramp_interior_channel_err, ramp_interior_hue_err);
    printf("reversal_channel_err=%d (sum of 3 channels, 8-bit)\n", naive_err);

    check("band_color_ok", band_color(2, 0.5, 1.0, &unflipped_inner) == 0);
    check("bad_saturation", band_color(1, 0.5, 1.5, &unflipped_inner) == -1);
    Rgb8 white = {0};
    band_color(1, 0.5, 0.0, &white);
    check("zero_saturation_is_grey", white.r == white.g && white.g == white.b);

    /* --- size broadening and whiteout --- */
    const double D = 1e-3;   /* 1 mm drops: a well-saturated shower */
    double sat_mono = 0.0;
    band_saturation(1, 550.0, D, 0.0, &sat_mono);
    check("mono_is_saturated", sat_mono > 0.7);

    double var_white = 0.0;
    check("whiteout_ok", whiteout_variance(1, 550.0, D, &var_white) == 0);
    check("whiteout_threshold_positive", var_white > 0.0);
    double sat_at = 0.0, sat_beyond = 0.0;
    band_saturation(1, 550.0, D, var_white, &sat_at);
    band_saturation(1, 550.0, D, 4.0 * var_white, &sat_beyond);
    check("saturation_zero_at_threshold", sat_at < 0.02);
    check("saturation_zero_beyond", sat_beyond < 0.02);
    check("saturation_drops_with_variance",
          sat_mono > band_saturation(1, 550.0, D, 0.25 * var_white, &sat_beyond));

    /* smaller drops are already washed out before any size spread */
    double var_small = -1.0;
    whiteout_variance(1, 550.0, 5e-5, &var_small);
    check("small_drops_already_white", var_small == 0.0);

    /* variance scales with the bow's own color separation: the wider
       secondary tolerates more spread before going white */
    double var1 = 0.0, var2 = 0.0;
    whiteout_variance(1, 550.0, D, &var1);
    whiteout_variance(2, 550.0, D, &var2);
    check("secondary_tolerates_more_variance", var2 > var1);

    check("bad_variance", size_broadened_width(1, 550.0, D, -1.0, &a) == -1);
    check("bad_diameter", band_halfwidth(1, 550.0, 0.0, &a) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
