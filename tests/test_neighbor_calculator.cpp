#include <stdio.h>
#include <cmath>
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"

using namespace cb;

int main() {
    int failed = 0;
    auto check = [&](const char* name, bool result) {
        printf("%s: %s\n", name, result ? "PASS" : "FAIL");
        if (!result) failed++;
    };
    const double epsilon = 0.5;
    const double sigma = 3.0;
    const double rCut = 8.0;
    const double rSkin = 1.0;
    std::vector<Atom> atoms;
    atoms.emplace_back(0, 1, 1.00784, Vec3{0,0,0}, Vec3{0,0,0}, 0.0);
    atoms.emplace_back(1, 1, 1.00784, Vec3{8.5,0,0}, Vec3{0,0,0}, 0.0);
    System system(atoms);
    Calculator cal(epsilon, sigma, rCut, rSkin);
    double energy = 0.0;
    check("Calculator runs", cal.calculate(system, &energy));
    check("Pair inside skin but outside cutoff", energy == 0.0);
    system.data().posX[1] = 7.5;
    check("No rebuild below skin threshold", cal.calculate(system, &energy));
    const double expected = lennardJones(7.5, epsilon, sigma);
    check("Reused list calculates correct energy", std::abs(energy - expected) < 1e-10);
    system.data().posX[1] = 7.0;
    check("Rebuild after displacement threshold", cal.calculate(system, &energy));
    const double rebuiltExpected = lennardJones(7.0, epsilon, sigma);
    check("Rebuilt list calculates correct energy", std::abs(energy - rebuiltExpected) < 1e-10);
    system.data().posX[1] = 9.5;
    check("Rebuild removes distant pair", cal.calculate(system, &energy));
    check("Distant pair has zero energy", energy == 0.0);
    printf("\n%d test(s) failed\n", failed);
    return failed == 0 ? 0 : 1;
}