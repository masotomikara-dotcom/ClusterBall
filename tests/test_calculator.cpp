#include <stdio.h>
#include <vector>
#include <cmath>
#include "include/core/system.hpp"
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"

bool near(double a, double b, double tolerance = 1e-9) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::abs(a - b) <= tolerance;
}
int main() {
    const double epsilon = 0.5;
    const double sigma = 3.0;
    const double tolerance = 1e-9;
    std::vector<cb::Atom> atoms;
    atoms.emplace_back(0, 1, 1.00784, cb::Vec3{0.0, 0.0, 0.0});
    atoms.emplace_back(1, 1, 1.00784, cb::Vec3{3.5, 0.0, 0.0});
    atoms.emplace_back(2, 1, 1.00784, cb::Vec3{0.0, 3.5, 0.0});
    cb::System system(atoms);
    cb::Calculator calculator(epsilon, sigma);
    double energy;
    if (!calculator.calculate(system, &energy)) {
        printf("Calculator failed\n");
        return 1;
    }
    const cb::AtomData& data = system.data();
    const std::size_t n = system.size();
    int failed = 0;
    printf("Calculator validation test\n\n");
    // 1: total force
    double totalFx = 0.0;
    double totalFy = 0.0;
    double totalFz = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        totalFx += data.forceX[i];
        totalFy += data.forceY[i];
        totalFz += data.forceZ[i];
    }
    const bool forcePass =
        near(totalFx, 0.0, tolerance) &&
        near(totalFy, 0.0, tolerance) &&
        near(totalFz, 0.0, tolerance);
    printf("Total force: %s\n", forcePass ? "PASS" : "FAIL");
    if (!forcePass) failed++;

    // 2: newtons third lae
    bool pairPass = true;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dx = data.posX[i] - data.posX[j];
            const double dy = data.posY[i] - data.posY[j];
            const double dz = data.posZ[i] - data.posZ[j];
            double fx1, fy1, fz1;
            double fx2, fy2, fz2;
            cb::lennardJonesForce3D(dx, dy, dz, epsilon, sigma, &fx1, &fy1, &fz1);
            cb::lennardJonesForce3D(-dx, -dy, -dz, epsilon, sigma, &fx2, &fy2, &fz2);
        if (!near(fx1, -fx2, tolerance)||
            !near(fy1, -fy2, tolerance)||
            !near(fz1, -fz2, tolerance)){
            pairPass = false;
        }
    }
}
    printf("Pair force antisymmetry: %s\n",
        pairPass ? "PASS" : "FAIL");

    if (!pairPass) failed++;
    // 3:total energy
    double expectedEnergy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dx = data.posX[i] - data.posX[j];
            const double dy = data.posY[i] - data.posY[j];
            const double dz = data.posZ[i] - data.posZ[j];
            const double r = std::sqrt(dx*dx + dy*dy + dz*dz);
            expectedEnergy += cb::lennardJones(r, epsilon, sigma);
        }
    }
    const bool energyPass = near(energy, expectedEnergy, tolerance);
    printf("Pair energy sum: %s\n",
        energyPass ? "PASS" : "FAIL");
    if (!energyPass) failed++;
    // 4: reversed atom order
    std::vector<cb::Atom> reversedAtoms;
    for (std::size_t i = n; i > 0; --i) {
        const std::size_t j = i - 1;
        reversedAtoms.emplace_back(
            atoms[j].id,
            atoms[j].Z,
            atoms[j].mass,
            atoms[j].pos,
            atoms[j].vel,
            atoms[j].charge
        );
    }
    cb::System reversedSystem(reversedAtoms);
    double reversedEnergy;
    const bool reversedCalc =
        calculator.calculate(reversedSystem, &reversedEnergy);
    const bool orderPass =
        reversedCalc && near(energy, reversedEnergy, tolerance);
    printf("Atom order invariance: %s\n",
        orderPass ? "PASS" : "FAIL");
    if (!orderPass) failed++;
    printf("\nEnergy: %.10f kJ/mol\n", energy);
    printf("\n");
    printf("%d test(s) failed\n", failed);
    return failed == 0 ? 0 : 1;
}