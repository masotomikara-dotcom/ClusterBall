#include "include/core/dynamics.hpp"
#include "include/core/boundary_conditions.hpp"
#include <cmath>
#include <cstddef>
#include <limits>
namespace cb {
namespace {
constexpr double FORCE_TO_ACCELERATION = 100.0;
constexpr double KINETIC_ENERGY_FACTOR = 0.005;
}
Dynamics::Dynamics(Calculator& calculator) : calculator_(calculator) {}
bool Dynamics::validateState(const System& system) const {
    const AtomData& atoms = system.data();
    const size_t n = system.size();
    if (n == 0) return false;
    if (atoms.mass.size() != n || atoms.posX.size() != n || atoms.posY.size() != n || atoms.posZ.size() != n ||
        atoms.velX.size() != n || atoms.velY.size() != n || atoms.velZ.size() != n ||
        atoms.forceX.size() != n || atoms.forceY.size() != n || atoms.forceZ.size() != n) return false;
    for (size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.mass[i]) || atoms.mass[i] <= 0.0) return false;
        if (!std::isfinite(atoms.posX[i]) || !std::isfinite(atoms.posY[i]) || !std::isfinite(atoms.posZ[i])) return false;
        if (!std::isfinite(atoms.velX[i]) || !std::isfinite(atoms.velY[i]) || !std::isfinite(atoms.velZ[i])) return false;
        if (!std::isfinite(atoms.forceX[i]) || !std::isfinite(atoms.forceY[i]) || !std::isfinite(atoms.forceZ[i])) return false;
    }
    return true;
}
bool Dynamics::calculateKineticEnergy(const System& system, double* energy) const {
    if (!energy || !validateState(system)) return false;
    const AtomData& atoms = system.data();
    double total = 0.0;
    for (size_t i = 0; i < system.size(); ++i) {
        const double v2 = atoms.velX[i] * atoms.velX[i] + atoms.velY[i] * atoms.velY[i] + atoms.velZ[i] * atoms.velZ[i];
        total += KINETIC_ENERGY_FACTOR * atoms.mass[i] * v2;
        if (!std::isfinite(total)) return false;
    }
    *energy = total;
    return true;
}
void Dynamics::clearForces(System& system) noexcept {
    AtomData& atoms = system.data();
    const size_t n = system.size();
    if (atoms.forceX.size() != n || atoms.forceY.size() != n || atoms.forceZ.size() != n) return;
    for (size_t i = 0; i < n; ++i) {
        atoms.forceX[i] = 0.0;
        atoms.forceY[i] = 0.0;
        atoms.forceZ[i] = 0.0;
    }
}
void Dynamics::saveState(const System& system) {
    const AtomData& atoms = system.data();
    posX_ = atoms.posX;
    posY_ = atoms.posY;
    posZ_ = atoms.posZ;
    forceX_ = atoms.forceX;
    forceY_ = atoms.forceY;
    forceZ_ = atoms.forceZ;
}
void Dynamics::restoreState(System& system) {
    if (system.size() != posX_.size() || system.size() != forceX_.size()) return;
    AtomData& atoms = system.data();
    atoms.posX = posX_;
    atoms.posY = posY_;
    atoms.posZ = posZ_;
    atoms.forceX = forceX_;
    atoms.forceY = forceY_;
    atoms.forceZ = forceZ_;
}
bool Dynamics::initialize(System& system, double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    *kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    reset();
    if (!validateState(system)) return false;
    double pe = 0.0;
    if (!calculator_.calculate(system, &pe) || !std::isfinite(pe)) {
        clearForces(system);
        return false;
    }
    double ke = 0.0;
    if (!calculateKineticEnergy(system, &ke)) {
        clearForces(system);
        return false;
    }
    initializedSystem_ = &system;
    atomCount_ = system.size();
    structureVersion_ = system.getStructureVersion();
    ready_ = true;
    *potentialEnergy = pe;
    *kineticEnergy = ke;
    return true;
}
bool Dynamics::synchronizeAfterMutation(System& system, double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    *kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    if (initializedSystem_ != &system) return false;
    ready_ = false;
    if (!validateState(system)) {
        clearForces(system);
        return false;
    }
    double pe = 0.0;
    if (!calculator_.calculate(system, &pe) || !std::isfinite(pe)) {
        clearForces(system);
        return false;
    }
    double ke = 0.0;
    if (!calculateKineticEnergy(system, &ke)) {
        clearForces(system);
        return false;
    }
    atomCount_ = system.size();
    structureVersion_ = system.getStructureVersion();
    ready_ = true;
    *potentialEnergy = pe;
    *kineticEnergy = ke;
    return true;
}
void Dynamics::rollback(System& system) {
    if (initializedSystem_ != &system || system.size() != posX_.size()) return;
    restoreState(system);
    double ignoredEnergy = 0.0;
    if (!calculator_.calculate(system, &ignoredEnergy)) restoreState(system);
}
bool Dynamics::step(System& system, double dt, double* potentialEnergy, double* kineticEnergy) {
    if (!potentialEnergy || !kineticEnergy) return false;
    *potentialEnergy = std::numeric_limits<double>::quiet_NaN();
    *kineticEnergy = std::numeric_limits<double>::quiet_NaN();
    if (!std::isfinite(dt) || dt <= 0.0) return false;
    if (!ready_ || initializedSystem_ != &system || system.size() != atomCount_ || system.getStructureVersion() != structureVersion_) return false;
    if (!validateState(system)) return false;
    AtomData& atoms = system.data();
    const size_t n = system.size();
    posX_.resize(n);
    posY_.resize(n);
    posZ_.resize(n);
    forceX_.resize(n);
    forceY_.resize(n);
    forceZ_.resize(n);
    velocityX_.resize(n);
    velocityY_.resize(n);
    velocityZ_.resize(n);
    saveState(system);
    for (size_t i = 0; i < n; ++i) {
        const double halfVx = atoms.velX[i] + 0.5 * FORCE_TO_ACCELERATION * atoms.forceX[i] / atoms.mass[i] * dt;
        const double halfVy = atoms.velY[i] + 0.5 * FORCE_TO_ACCELERATION * atoms.forceY[i] / atoms.mass[i] * dt;
        const double halfVz = atoms.velZ[i] + 0.5 * FORCE_TO_ACCELERATION * atoms.forceZ[i] / atoms.mass[i] * dt;
        Vec3 nextPosition{atoms.posX[i] + halfVx * dt, atoms.posY[i] + halfVy * dt, atoms.posZ[i] + halfVz * dt};
        if (!std::isfinite(halfVx) || !std::isfinite(halfVy) || !std::isfinite(halfVz) ||
            !std::isfinite(nextPosition.x) || !std::isfinite(nextPosition.y) || !std::isfinite(nextPosition.z)) {
            restoreState(system);
            return false;
        }
        try {
            nextPosition = BoundaryConditions::wrap(nextPosition, system.getBoundary());
        } catch (...) {
            restoreState(system);
            return false;
        }
        atoms.posX[i] = nextPosition.x;
        atoms.posY[i] = nextPosition.y;
        atoms.posZ[i] = nextPosition.z;
        velocityX_[i] = halfVx;
        velocityY_[i] = halfVy;
        velocityZ_[i] = halfVz;
    }
    double pe = 0.0;
    if (!calculator_.calculate(system, &pe) || !std::isfinite(pe)) {
        restoreState(system);
        return false;
    }
    double ke = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double vx = velocityX_[i] + 0.5 * FORCE_TO_ACCELERATION * atoms.forceX[i] / atoms.mass[i] * dt;
        const double vy = velocityY_[i] + 0.5 * FORCE_TO_ACCELERATION * atoms.forceY[i] / atoms.mass[i] * dt;
        const double vz = velocityZ_[i] + 0.5 * FORCE_TO_ACCELERATION * atoms.forceZ[i] / atoms.mass[i] * dt;
        if (!std::isfinite(vx) || !std::isfinite(vy) || !std::isfinite(vz)) {
            restoreState(system);
            return false;
        }
        velocityX_[i] = vx;
        velocityY_[i] = vy;
        velocityZ_[i] = vz;
        const double v2 = vx * vx + vy * vy + vz * vz;
        ke += KINETIC_ENERGY_FACTOR * atoms.mass[i] * v2;
        if (!std::isfinite(ke)) {
            restoreState(system);
            return false;
        }
    }
    for (size_t i = 0; i < n; ++i) {
        atoms.velX[i] = velocityX_[i];
        atoms.velY[i] = velocityY_[i];
        atoms.velZ[i] = velocityZ_[i];
    }
    ++stepCount_;
    *potentialEnergy = pe;
    *kineticEnergy = ke;
    return true;
}
void Dynamics::reset() noexcept {
    initializedSystem_ = nullptr;
    atomCount_ = 0;
    structureVersion_ = 0;
    stepCount_ = 0;
    ready_ = false;
}
std::uint64_t Dynamics::getStepCount() const noexcept {
    return stepCount_;
}
}