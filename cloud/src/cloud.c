/* cloud */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* cloud: coverage from density threshold */
static double coverage(double threshold) {
    if (threshold < 0.0 || threshold > 1.0) return -1.0;
    return 1.0 - threshold;
}
/* optical depth accumulates along the ray */
static double optical(double density, double thickness) {
    if (density < 0.0 || thickness < 0.0) return -1.0;
    return density * thickness;
}
/* transmittance saturates, so thicker clouds stop darkening */
static double transmit(double tau) { return tau < 0.0 ? -1.0 : exp(-tau); }
int main(void) {
    check("cov", fabs(coverage(0.3) - 0.7) < 1e-9);
    check("cov_bad", coverage(1.5) < 0.0);
    check("opt", fabs(optical(2.0, 3.0) - 6.0) < 1e-9);
    check("opt_bad", optical(-1.0, 1.0) < 0.0);
    check("trans", transmit(0.0) == 1.0);
    check("saturates", transmit(10.0) < 0.001);
    check("t_bad", transmit(-1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
