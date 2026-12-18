#include"include/cal/calculator.hpp"
#include"include/cal/potential.hpp"
#include "include/core/boundary_conditions.hpp"
#include<cmath>
#include<cstddef>
#include <algorithm>

namespace cb {
Calculator::Calculator(double epsilon, double sigma, double rCut, double rSkin)
    : epsilon(epsilon), sigma(sigma), neighborList(rCut, rSkin) {}

bool Calculator::calculate(System& system, double* totalEnergy) {
    if (!totalEnergy) return false;
    *totalEnergy = NAN;
    if (!std::isfinite(epsilon) || !std::isfinite(sigma) || epsilon < 0.0 || sigma <= 0.0) return false;
    AtomData& atoms = system.data();
    const std::size_t n = system.size();
    if (atoms.id.size() != n || atoms.Z.size() != n || atoms.mass.size() != n ||
        atoms.posX.size() != n || atoms.posY.size() != n || atoms.posZ.size() != n ||
        atoms.velX.size() != n || atoms.velY.size() != n || atoms.velZ.size() != n ||
        atoms.forceX.size() != n || atoms.forceY.size() != n || atoms.forceZ.size() != n ||
        atoms.charge.size() != n || atoms.dipX.size() != n || atoms.dipY.size() != n ||
        atoms.dipZ.size() != n) return false;
    const Boundary& boundary = system.getBoundary();
    if (boundary.mode != BoundaryMode::Isolated && boundary.mode != BoundaryMode::Periodic) return false;
    if (boundary.mode == BoundaryMode::Periodic) {
        const Vec3& box = boundary.boxSize;
        if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x <= 0.0 || box.y <= 0.0 || box.z <= 0.0) return false;
        if (neighborList.getCutoff() + neighborList.getSkin() >= 0.5 * std::min({box.x,box.y,box.z})) return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.posX[i]) || !std::isfinite(atoms.posY[i]) || !std::isfinite(atoms.posZ[i])) return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        atoms.forceX[i] = 0.0;
        atoms.forceY[i] = 0.0;
        atoms.forceZ[i] = 0.0;
    }
    if (neighborList.needsRebuild(system)) {
        try {
            neighborList.build(system);
        } catch (...) {
            return false;
        }
    }
    double energy = 0.0;
    const double rCut2 = neighborList.getCutoff() * neighborList.getCutoff();
    for (const NeighborPair& pair : neighborList.getPairs()) {
        const std::size_t i = pair.i;
        const std::size_t j = pair.j;
        if (i >= n || j >= n || i >= j) return false;
        Vec3 delta{atoms.posX[i] - atoms.posX[j],atoms.posY[i] - atoms.posY[j],atoms.posZ[i] - atoms.posZ[j]};
        delta = BoundaryConditions::minimumImage(delta,boundary);
        const double dx = delta.x;
        const double dy = delta.y;
        const double dz = delta.z;
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (!std::isfinite(r2) || r2 <= 0.0) return false;
        if (r2 > rCut2) continue;
        const double r = std::sqrt(r2);
        const double pairEnergy = lennardJones(r, epsilon, sigma);
        double fx, fy, fz;
        lennardJonesForce3D(dx, dy, dz, epsilon, sigma, &fx, &fy, &fz);
        if (!std::isfinite(pairEnergy) || !std::isfinite(fx) || !std::isfinite(fy) || !std::isfinite(fz)) {
            for (std::size_t k = 0; k < n; ++k) {
                atoms.forceX[k] = 0.0;
                atoms.forceY[k] = 0.0;
                atoms.forceZ[k] = 0.0;
            }
            return false;
        }
        energy += pairEnergy;
        atoms.forceX[i] += fx;
        atoms.forceY[i] += fy;
        atoms.forceZ[i] += fz;
        atoms.forceX[j] -= fx;
        atoms.forceY[j] -= fy;
        atoms.forceZ[j] -= fz;
    }
    if (!std::isfinite(energy)) {
        for (std::size_t i = 0; i < n; ++i) {
            atoms.forceX[i] = 0.0;
            atoms.forceY[i] = 0.0;
            atoms.forceZ[i] = 0.0;
        }
        return false;
    }
    *totalEnergy = energy;
    return true;
}
std::uint64_t Calculator::getNeighborRebuildCount() const noexcept {
    return neighborList.getRebuildCount();
}
}