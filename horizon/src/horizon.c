/* horizon */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* horizon: the haze band and where it sits */
static double haze_weight(double elevation_deg) {
    if (elevation_deg < 0.0) return -1.0;
    return exp(-elevation_deg / 10.0);
}
/* mixture between sky colour and haze colour */
static double mix(double sky, double haze_c, double w) {
    if (w < 0.0 || w > 1.0) return -1.0;
    return sky * (1.0 - w) + haze_c * w;
}
int main(void) {
    check("at_horizon", fabs(haze_weight(0.0) - 1.0) < 1e-9);
    check("up_less", haze_weight(30.0) < 0.1);
    check("bad", haze_weight(-1.0) < 0.0);
    check("mix0", fabs(mix(1.0, 2.0, 0.0) - 1.0) < 1e-9);
    check("mix1", fabs(mix(1.0, 2.0, 1.0) - 2.0) < 1e-9);
    check("mix_bad", mix(1.0, 2.0, 2.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
