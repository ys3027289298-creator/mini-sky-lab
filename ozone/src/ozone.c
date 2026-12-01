/* ozone */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* ozone: absorption peaks in green, so zenith loses green first */
static double absorb(double coeff, double path) {
    if (coeff < 0.0 || path < 0.0) return -1.0;
    return exp(-coeff * path);
}
/* the path through the layer is shortest at zenith */
static double path(double zenith_deg) {
    if (zenith_deg < 0.0 || zenith_deg > 90.0) return -1.0;
    double c = cos(zenith_deg * M_PI / 180.0);
    return c > 1e-3 ? 1.0 / c : 1e6;
}
int main(void) {
    check("trans", fabs(absorb(0.0, 5.0) - 1.0) < 1e-9);
    check("absorbs", absorb(1.0, 1.0) < 1.0);
    check("deeper", absorb(1.0, 2.0) < absorb(1.0, 1.0));
    check("a_bad", absorb(-1.0, 1.0) < 0.0);
    check("zenith", fabs(path(0.0) - 1.0) < 1e-9);
    check("horizon", path(90.0) > 1e5);
    check("p_bad", path(-1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
