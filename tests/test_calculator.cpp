#include <cstdio>
#include <vector>
#include <cmath>
#include "include/core/system.hpp"
#include "include/cal/calculator.hpp"
#include "include/cal/potential.hpp"

bool near(double a, double b, double tolerance = 1e-9) {
    return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= tolerance;
}
int main() {
    const double epsilon = 0.5;
    const double sigma = 3.0;
    const double rCut = 8.0;
    const double rSkin = 1.0;
    const double tolerance = 1e-9;
    std::vector<cb::Atom> atoms;
    atoms.emplace_back(0, 1, 1.00784, cb::Vec3{0.0, 0.0, 0.0});
    atoms.emplace_back(1, 1, 1.00784, cb::Vec3{3.5, 0.0, 0.0});
    atoms.emplace_back(2, 1, 1.00784, cb::Vec3{0.0, 3.5, 0.0});
    cb::System system(atoms);
    cb::Calculator calculator(epsilon, sigma, rCut, rSkin);
    double energy = 0.0;
    if (!calculator.calculate(system, &energy)) {
        std::printf("Calculator returned false\n");
        return 1;
    }
    const cb::AtomData& data = system.data();
    const std::size_t n = system.size();
    int failed = 0;
    std::printf("Calculator test\n");
    std::printf("epsilon: %.12f\n", epsilon);
    std::printf("sigma: %.12f\n", sigma);
    std::printf("rCut: %.12f\n", rCut);
    std::printf("rSkin: %.12f\n", rSkin);
    std::printf("atom count: %zu\n", n);
    std::printf("calculator energy: %.15f kJ/mol\n", energy);
    double totalFx = 0.0;
    double totalFy = 0.0;
    double totalFz = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        totalFx += data.forceX[i];
        totalFy += data.forceY[i];
        totalFz += data.forceZ[i];
        std::printf(
            "atom %llu pos %.12f %.12f %.12f force %.15f %.15f %.15f\n",
            static_cast<unsigned long long>(data.id[i]),
            data.posX[i], data.posY[i], data.posZ[i],
            data.forceX[i], data.forceY[i], data.forceZ[i]
        );
    }
    const bool forcePass =
        near(totalFx, 0.0, tolerance) &&
        near(totalFy, 0.0, tolerance) &&
        near(totalFz, 0.0, tolerance);
    std::printf("total_force %.15e %.15e %.15e\n", totalFx, totalFy, totalFz);
    if (!forcePass) failed++;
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
            const double errorX = std::abs(fx1 + fx2);
            const double errorY = std::abs(fy1 + fy2);
            const double errorZ = std::abs(fz1 + fz2);
            std::printf(
                "pair_force %llu %llu f1 %.15f %.15f %.15f f2 %.15f %.15f %.15f error %.15e %.15e %.15e\n",
                static_cast<unsigned long long>(data.id[i]),
                static_cast<unsigned long long>(data.id[j]),
                fx1, fy1, fz1, fx2, fy2, fz2,
                errorX, errorY, errorZ
            );
            if (!near(fx1, -fx2, tolerance) ||
                !near(fy1, -fy2, tolerance) ||
                !near(fz1, -fz2, tolerance)) {
                pairPass = false;
            }
        }
    }
    if (!pairPass) failed++;
    double expectedEnergy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dx = data.posX[i] - data.posX[j];
            const double dy = data.posY[i] - data.posY[j];
            const double dz = data.posZ[i] - data.posZ[j];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double pairEnergy = cb::lennardJones(r, epsilon, sigma);
            expectedEnergy += pairEnergy;
            std::printf(
                "pair_energy %llu %llu distance %.12f energy %.15f\n",
                static_cast<unsigned long long>(data.id[i]),
                static_cast<unsigned long long>(data.id[j]),
                r, pairEnergy
            );
        }
    }
    const double energyError = std::abs(energy - expectedEnergy);
    const bool energyPass = near(energy, expectedEnergy, tolerance);
    std::printf("pair_energy_sum: %.15f kJ/mol\n", expectedEnergy);
    std::printf("energy_error: %.15e kJ/mol\n", energyError);
    if (!energyPass) failed++;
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
    double reversedEnergy = 0.0;
    const bool reversedCalc = calculator.calculate(reversedSystem, &reversedEnergy);
    const double orderError = reversedCalc ? std::abs(energy - reversedEnergy) : NAN;
    std::printf("reversed_energy: %.15f kJ/mol\n", reversedEnergy);
    std::printf("order_error: %.15e kJ/mol\n", orderError);
    const bool orderPass = reversedCalc && near(energy, reversedEnergy, tolerance);
    if (!orderPass) failed++;
    std::printf("%d test(s) failed\n", failed);
    return failed == 0 ? 0 : 1;
}