/* exposure */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* exposure: auto exposure from average luminance */
static double ev(double lum, double key) {
    if (lum <= 0.0 || key <= 0.0) return -1.0;
    return log2(key / lum);
}
/* a change of one EV doubles the light */
static double gain(double ev_stop) { return pow(2.0, ev_stop); }
/* adapting slowly avoids the sudden shift players notice */
static double adapt(double current, double target, double rate, double dt) {
    if (rate <= 0.0 || dt < 0.0) return -1.0;
    return current + (target - current) * (1.0 - exp(-rate * dt));
}
int main(void) {
    check("ev", fabs(ev(0.18, 0.18)) < 1e-9);
    check("brighter_needs_less", ev(1.0, 0.18) < 0.0);
    check("bad", ev(0.0, 0.18) < 0.0);
    check("gain", fabs(gain(1.0) - 2.0) < 1e-9);
    check("adapt", adapt(0.0, 1.0, 1.0, 1.0) > 0.6);
    check("adapt_bad", adapt(0.0, 1.0, 0.0, 1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
