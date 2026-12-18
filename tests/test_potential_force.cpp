#include <stdio.h>
#include <math.h>
#include "include/cal/potential.hpp"

int main() {
    const double epsilon = 0.5;
    const double sigma = 3.0;
    const double h = 1e-5;
    const double tolerance = 1e-7;
    const double distances[] = {
        2.8, 3.0, 3.2, 3.5, 4.0, 5.0
    };
    const int count = sizeof(distances) / sizeof(distances[0]);
    int failed = 0;
    printf("Lennard-Jones force derivative test\n");
    printf("epsilon = %.4f, sigma = %.4f\n\n", epsilon, sigma);
    printf("%-10s %-16s %-16s %-14s %s\n",
        "r (A)", "Analytic", "Numeric", "Rel. error", "Result");
    for (int i = 0; i < count; ++i) {
        const double r = distances[i];
        const double analytic =
            cb::lennardJonesForce(r, epsilon, sigma);
        const double uPlus =
            cb::lennardJones(r + h, epsilon, sigma);
        const double uMinus =
            cb::lennardJones(r - h, epsilon, sigma);
        const double numeric =
            -(uPlus - uMinus) / (2.0 * h);
        const double error = fabs(analytic - numeric);
        const double denominator =
            fmax(fabs(analytic), fabs(numeric));
        const double relativeError =
            denominator > 0.0 ? error / denominator : error;
        const bool pass =
            isfinite(analytic) &&
            isfinite(numeric) &&
            relativeError < tolerance;
        if (!pass) failed++;
        printf("%-10.4f %-16.10f %-16.10f %-14.3e %s\n",
            r, analytic, numeric, relativeError,
            pass ? "PASS" : "FAIL");
    }
    printf("\n");
    if (failed == 0) {
        printf("ALL TESTS PASSED\n");
        return 0;
    }
    printf("%d TEST(S) FAILED\n", failed);
    return 1;
}