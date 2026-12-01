/* moon */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* moon: angular size and phase fraction */
static double angular(double radius, double distance) {
    if (radius <= 0.0 || distance <= 0.0) return -1.0;
    return 2.0 * atan(radius / distance);
}
/* illuminated fraction from the phase angle */
static double phase(double angle_deg) {
    if (angle_deg < 0.0 || angle_deg > 180.0) return -1.0;
    return 0.5 * (1.0 + cos(angle_deg * M_PI / 180.0));
}
int main(void) {
    check("size", angular(1.0, 100.0) > 0.0);
    check("closer_bigger", angular(1.0, 50.0) > angular(1.0, 100.0));
    check("a_bad", angular(0.0, 100.0) < 0.0);
    check("full", fabs(phase(0.0) - 1.0) < 1e-9);
    check("half", fabs(phase(90.0) - 0.5) < 1e-9);
    check("new", fabs(phase(180.0)) < 1e-9);
    check("p_bad", phase(200.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
