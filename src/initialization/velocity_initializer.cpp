#include "include/initialization/velocity_initializer.hpp"
#include <cmath>
#include <cstddef>

namespace cb {
namespace {
constexpr double GAS_R = 0.00831446261815324;
constexpr double KINETIC_FACTOR = 0.005;
}
bool initializeVelocities(System& system, double temperature, RandomEngine& random) {
    if (!std::isfinite(temperature) || temperature < 0.0) return false;
    const std::size_t n = system.size();
    if (n == 0) return false;
    AtomData& atoms = system.data();
    if (atoms.mass.size() != n || atoms.velX.size() != n || atoms.velY.size() != n || atoms.velZ.size() != n) return false;
    if (temperature == 0.0) {
        for (std::size_t i = 0; i < n; ++i) {
            atoms.velX[i] = 0.0;
            atoms.velY[i] = 0.0;
            atoms.velZ[i] = 0.0;
        }
        return true;
    }
    if (n < 2) return false;
    double totalMass = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.mass[i]) || atoms.mass[i] <= 0.0) return false;
        totalMass += atoms.mass[i];
        if (!std::isfinite(totalMass)) return false;
    }
    NormalSampler normal(random);
    for (std::size_t i = 0; i < n; ++i) {
        const double sigma = std::sqrt((GAS_R * temperature) / (2.0 * KINETIC_FACTOR * atoms.mass[i]));
        if (!std::isfinite(sigma) || sigma <= 0.0) return false;
        atoms.velX[i] = sigma * normal.sample();
        atoms.velY[i] = sigma * normal.sample();
        atoms.velZ[i] = sigma * normal.sample();
    }
    normal.commit(random);
    double momentumX = 0.0;
    double momentumY = 0.0;
    double momentumZ = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        momentumX += atoms.mass[i] * atoms.velX[i];
        momentumY += atoms.mass[i] * atoms.velY[i];
        momentumZ += atoms.mass[i] * atoms.velZ[i];
    }
    if (!std::isfinite(momentumX) || !std::isfinite(momentumY) || !std::isfinite(momentumZ)) return false;
    const double centerX = momentumX / totalMass;
    const double centerY = momentumY / totalMass;
    const double centerZ = momentumZ / totalMass;
    double kineticEnergy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        atoms.velX[i] -= centerX;
        atoms.velY[i] -= centerY;
        atoms.velZ[i] -= centerZ;
        const double v2 = atoms.velX[i] * atoms.velX[i] + atoms.velY[i] * atoms.velY[i] + atoms.velZ[i] * atoms.velZ[i];
        kineticEnergy += KINETIC_FACTOR * atoms.mass[i] * v2;
    }
    const double degreesOfFreedom = 3.0 * static_cast<double>(n) - 3.0;
    const double targetEnergy = 0.5 * degreesOfFreedom * GAS_R * temperature;
    if (!std::isfinite(kineticEnergy) || kineticEnergy <= 0.0 || !std::isfinite(targetEnergy) || targetEnergy <= 0.0) return false;
    const double scale = std::sqrt(targetEnergy / kineticEnergy);
    if (!std::isfinite(scale) || scale <= 0.0) return false;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.velX[i] * scale) || !std::isfinite(atoms.velY[i] * scale) || !std::isfinite(atoms.velZ[i] * scale)) return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        atoms.velX[i] *= scale;
        atoms.velY[i] *= scale;
        atoms.velZ[i] *= scale;
    }
    return true;
}
}