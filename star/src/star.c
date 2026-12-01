/* star */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* star: brightness scaling and the cutoff below which nothing shows */
static double magnitude_to_flux(double mag) { return pow(10.0, -0.4 * mag); }
/* a star is drawn only when its flux exceeds the display floor */
static int visible(double mag, double limit) {
    if (limit <= 0.0) return -1;
    return magnitude_to_flux(mag) >= limit ? 1 : 0;
}
int main(void) {
    check("bright", magnitude_to_flux(0.0) == 1.0);
    check("dimmer", magnitude_to_flux(1.0) < 1.0);
    check("faint", magnitude_to_flux(5.0) <= 0.0101);   /* 5 mag is exactly 1e-2 */
    check("vis", visible(0.0, 0.01) == 1);
    check("invis", visible(10.0, 0.01) == 0);
    check("bad", visible(0.0, 0.0) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
