#include <stdio.h>
#include <cmath>
#include <vector>
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"
using namespace cb;

bool closeEnough(double a, double b, double tolerance = 1e-10) {
    return std::abs(a - b) <= tolerance * (1.0 + std::max(std::abs(a), std::abs(b)));
}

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
    atoms.emplace_back(1, 1, 1.008, Vec3{0, 0, 0}, Vec3{0, 0, 0}, 0.0);
    atoms.emplace_back(2, 1, 1.008, Vec3{3.4, 0, 0}, Vec3{0, 0, 0}, 0.0);
    atoms.emplace_back(3, 1, 1.008, Vec3{0, 4.0, 0}, Vec3{0, 0, 0}, 0.0);
    atoms.emplace_back(4, 1, 1.008, Vec3{4.0, 4.0, 0}, Vec3{0, 0, 0}, 0.0);
    atoms.emplace_back(5, 1, 1.008, Vec3{14.0, 0, 0}, Vec3{0, 0, 0}, 0.0);
    System system(atoms);
    Calculator calculator(epsilon, sigma, rCut, rSkin);
    double neighborEnergy = 0.0;
    const bool calculated = calculator.calculate(system, &neighborEnergy);
    check("NeighborList calculation", calculated);
    if (!calculated) return 1;
    const auto& data = system.data();
    const std::size_t n = system.size();
    std::vector<double> refX(n, 0.0);
    std::vector<double> refY(n, 0.0);
    std::vector<double> refZ(n, 0.0);
    double bruteEnergy = 0.0;
    const double rCut2 = rCut * rCut;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dx = data.posX[i] - data.posX[j];
            const double dy = data.posY[i] - data.posY[j];
            const double dz = data.posZ[i] - data.posZ[j];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > rCut2) continue;
            const double r = std::sqrt(r2);
            bruteEnergy += lennardJones(r, epsilon, sigma);
            double fx, fy, fz;
            lennardJonesForce3D(dx, dy, dz, epsilon, sigma, &fx, &fy, &fz);
            refX[i] += fx;
            refY[i] += fy;
            refZ[i] += fz;
            refX[j] -= fx;
            refY[j] -= fy;
            refZ[j] -= fz;
        }
    }
    check("Energy matches brute-force",
          closeEnough(neighborEnergy, bruteEnergy));
    bool forcesMatch = true;
    for (std::size_t i = 0; i < n; ++i) {
        if (!closeEnough(data.forceX[i], refX[i]) ||
            !closeEnough(data.forceY[i], refY[i]) ||
            !closeEnough(data.forceZ[i], refZ[i])) {
            forcesMatch = false;
            break;
        }
    }
    check("All atom forces match brute-force", forcesMatch);
    double sumX = 0.0;
    double sumY = 0.0;
    double sumZ = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        sumX += data.forceX[i];
        sumY += data.forceY[i];
        sumZ += data.forceZ[i];
    }
    check("Total force is conserved",
          closeEnough(sumX, 0.0) &&
          closeEnough(sumY, 0.0) &&
          closeEnough(sumZ, 0.0));
    printf("\nNeighborList energy: %.12f kJ/mol\n", neighborEnergy);
    printf("Brute-force energy:  %.12f kJ/mol\n", bruteEnergy);
    printf("%d test(s) failed\n", failed);
    return failed == 0 ? 0 : 1;
}