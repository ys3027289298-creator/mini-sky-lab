
/* cloud: two-layer cloud parallax, relative visual speed and alternation period. */
#include <stdio.h>
#include <string.h>
#include <math.h>

/*
  Parallax geometry. A cloud at altitude h, true wind speed v, seen by an
  observer whose reference screen sits at distance D. A small horizontal
  displacement dx projects to a screen displacement D*h/(L^2+h^2)*dx, so the
  apparent (visual) speed on the screen is

      v_app = v * D * h / (L^2 + h^2).

  For a cloud passing near the zenith, L -> 0, this reduces to the inverse-height
  parallax used below:

      v_app = v * D / h.

  The higher the cloud, the smaller its visual speed: cirrus (high) drifts
  slower than cumulus (low), matching what a player actually sees. Note the
  ratio is D/h, not h/D: a literal h/D would make distant clouds move *faster*,
  contradicting both the geometry and the observation.
*/
static int apparent_speed(float v, float h, float D, float* out) {
    if (h <= 0.0f || D <= 0.0f) return -1;
    *out = v * D / h;
    return 0;
}

/*
  Relative visual speed between the low cumulus layer (1) and the high cirrus
  layer (2). The cumulus overtakes the cirrus on screen, so the occlusion
  relationship changes at exactly this rate:

      dv = v_app1 - v_app2 = D * (v1/h1 - v2/h2).

  Returns -1 on bad geometry, -2 when the cirrus would not be overtaken
  (v1/h1 <= v2/h2 means the layering never swaps on screen).
*/
static int relative_speed(float h1, float h2, float v1, float v2, float D, float* out) {
    if (h1 <= 0.0f || h2 <= 0.0f || D <= 0.0f) return -1;
    float dv = D * (v1 / h1 - v2 / h2);
    if (dv <= 0.0f) return -2;
    *out = dv;
    return 0;
}

/*
  One alternation is one full cloud-feature spacing S of relative drift, after
  which the same pair of clouds has swapped front/back once. Hence

      T = S / dv = S / [ D * (v1/h1 - v2/h2) ].

  Given an acceptable period window [T_lo, T_hi], invert for the cirrus
  altitude range (cumulus height h1 and both wind speeds held fixed):

      h2(T) = v2 / ( v1/h1 - S/(D*T) ).
*/
static int alternation_period(float h1, float h2, float v1, float v2, float D, float S, float* out) {
    if (S <= 0.0f) return -1;
    float dv = 0.0f;
    int rc = relative_speed(h1, h2, v1, v2, D, &dv);
    if (rc != 0) return rc;
    *out = S / dv;
    return 0;
}

static int cirrus_height_for_period(float T, float h1, float v1, float v2, float D, float S, float* out) {
    if (T <= 0.0f || h1 <= 0.0f || D <= 0.0f || S <= 0.0f) return -1;
    float denom = v1 / h1 - S / (D * T);
    if (denom <= 0.0f) return -2; /* period unreachable: relative speed too small */
    *out = v2 / denom;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const float D = 2000.0f;   /* observation distance, m */
    const float S = 1000.0f;   /* cloud feature spacing, m */
    const float h1 = 1000.0f;  /* cumulus altitude, m */
    const float h2 = 3000.0f;  /* cirrus altitude, m   (height difference 2000 m) */
    const float v1 = 10.0f;    /* cumulus true wind, m/s */
    const float v2 = 5.0f;     /* cirrus true wind, m/s */

    float a = 0.0f, b = 0.0f;

    /* apparent speeds: low cloud visibly faster than high cloud */
    check("apparent_ok", apparent_speed(v1, h1, D, &a) == 0
                      && apparent_speed(v2, h2, D, &b) == 0);
    check("apparent_values", fabsf(a - 20.0f) < 1e-5f && fabsf(b - (10.0f / 3.0f)) < 1e-5f);
    check("low_overtakes_high", a > b);

    /* doubling altitude halves apparent speed at fixed wind */
    float hi = 0.0f;
    apparent_speed(v1, 2.0f * h1, D, &hi);
    check("inverse_height", fabsf(hi - a * 0.5f) < 1e-5f);
    check("bad_apparent", apparent_speed(v1, 0.0f, D, &a) == -1);

    /* relative visual speed: D*(v1/h1 - v2/h2) = 2000*(0.01 - 0.0016667) = 16.6667 */
    float dv = 0.0f;
    check("relative_ok", relative_speed(h1, h2, v1, v2, D, &dv) == 0);
    check("relative_value", fabsf(dv - (50.0f / 3.0f)) < 1e-4f);

    /* no overtaking when the high layer visually keeps up: error, not a negative period */
    check("no_overtake", relative_speed(h1, h2, 1.0f, 5.0f, D, &dv) == -2);
    check("bad_relative", relative_speed(0.0f, h2, v1, v2, D, &dv) == -1);

    /* alternation period: S/dv = 1000 / 16.6667 = 60 s exactly */
    float T = 0.0f;
    check("period_ok", alternation_period(h1, h2, v1, v2, D, S, &T) == 0);
    check("period_sixty", fabsf(T - 60.0f) < 1e-4f);
    check("bad_spacing", alternation_period(h1, h2, v1, v2, D, 0.0f, &T) == -1);

    /* tighter spacing or wider relative speed shortens the period */
    float T_fast = 0.0f, T_slow = 0.0f;
    alternation_period(h1, h2, v1, v2, D, S * 0.5f, &T_fast);
    alternation_period(h1, h2, v1, v2, D, S * 2.0f, &T_slow);
    check("period_scales_with_spacing", T_fast < T && T_slow > T);

    /*
      Perceptual window: faster than 55 s reads as cut-scene flicker, slower than
      65 s hides the layering. Invert it to a cirrus-altitude (and thus height-
      difference) range, then confirm the operating point sits inside it.
    */
    float h_fast = 0.0f, h_slow = 0.0f;
    check("invert_ok", cirrus_height_for_period(55.0f, h1, v1, v2, D, S, &h_fast) == 0
                    && cirrus_height_for_period(65.0f, h1, v1, v2, D, S, &h_slow) == 0);
    check("invert_range", h_slow < h2 && h2 < h_fast); /* shorter T needs higher cirrus */
    check("invert_roundtrip", fabsf(h_fast - 5500.0f) < 1.0f && fabsf(h_slow - (6500.0f / 3.0f)) < 1.0f);
    check("height_diff_band", (h_slow - h1) < (h2 - h1) && (h2 - h1) < (h_fast - h1));

    /* round-trip: period computed from an inverted height returns the input period */
    float back = 0.0f;
    alternation_period(h1, h_fast, v1, v2, D, S, &back);
    check("roundtrip", fabsf(back - 55.0f) < 1e-3f);

    /* an unreachable period (relative speed capped) is rejected, not silently wrong */
    check("unreachable_period", cirrus_height_for_period(30.0f, h1, v1, v2, D, S, &h_fast) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
