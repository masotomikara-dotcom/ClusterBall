//test for calculator, does it actually calculate or casue it have clean data 
#include<stdio.h>
#include<math.h>
#include"include/cal/calculator.hpp"

using namespace cb;

int main() {
    int failed = 0;
    auto check = [&](const char* name, bool result) {
        printf("%s: %s\n", name, result ? "PASS" : "FAIL");
        if (!result) failed++;
    };
    Calculator cal(0.5, 3.0);
    std::vector<Atom> atoms;
    atoms.emplace_back(0, 1, 1.00784, Vec3{0,0,0}, Vec3{0,0,0}, 0.0);
    atoms.emplace_back(1, 1, 1.00784, Vec3{3.5,0,0}, Vec3{0,0,0}, 0.0);
    System system(atoms);
    double energy = 0.0;
    check("Normal input", cal.calculate(system, &energy));
    check("Null energy pointer", !cal.calculate(system, nullptr));
    Calculator badEpsilon(-0.5, 3.0);
    Calculator badSigma(0.5, 0.0);
    check("Negative epsilon", !badEpsilon.calculate(system, &energy));
    check("Zero sigma", !badSigma.calculate(system, &energy));
    std::vector<Atom> overlap;
    overlap.emplace_back(0, 1, 1.00784, Vec3{0,0,0}, Vec3{0,0,0}, 0.0);
    overlap.emplace_back(1, 1, 1.00784, Vec3{0,0,0}, Vec3{0,0,0}, 0.0);
    System overlapSystem(overlap);
    check("Zero-distance pair", !cal.calculate(overlapSystem, &energy));
    System emptySystem({});
    check("Empty system", cal.calculate(emptySystem, &energy) && energy == 0.0);
    printf("\n%d test(s) failed\n", failed);
    return failed == 0 ? 0 : 1;
}