#include"include/cal/calculator.hpp"
#include "include/core/boundary_conditions.hpp"
#include<cmath>
#include<cstddef>

namespace cb {
Calculator::Calculator(double epsilon, double sigma, double rCut, double rSkin)
    : epsilon(epsilon),
      sigma(sigma),
      sigma2(sigma * sigma),
      validParams(std::isfinite(epsilon) && std::isfinite(sigma) && epsilon >= 0.0 && sigma > 0.0 && std::isfinite(sigma2)),
      neighborList(rCut, rSkin) {}

bool Calculator::calculate(System& system, double* totalEnergy) {
    if (!totalEnergy) return false;
    *totalEnergy = NAN;
    if (!validParams) return false;
    AtomData& atoms = system.data();
    const std::size_t n = system.size();
    if (atoms.posX.size() != n || atoms.posY.size() != n || atoms.posZ.size() != n ||
        atoms.forceX.size() != n || atoms.forceY.size() != n || atoms.forceZ.size() != n) return false;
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
    const Boundary& boundary = system.getBoundary();
    double energy = 0.0;
    const double rCut2 = neighborList.getCutoff() * neighborList.getCutoff();
    for (const NeighborPair& pair : neighborList.getPairs()) {
        const std::size_t i = pair.i;
        const std::size_t j = pair.j;
        Vec3 delta{atoms.posX[i] - atoms.posX[j], atoms.posY[i] - atoms.posY[j], atoms.posZ[i] - atoms.posZ[j]};
        delta = BoundaryConditions::minimumImageUnchecked(delta, boundary);
        const double dx = delta.x;
        const double dy = delta.y;
        const double dz = delta.z;
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (!std::isfinite(r2) || r2 <= 0.0) return false;
        if (r2 > rCut2) continue;
        const double sr2 = sigma2 / r2;
        const double sr6 = sr2 * sr2 * sr2;
        const double pairEnergy = 4.0 * epsilon * (sr6 * sr6 - sr6);
        const double fOverR = (24.0 * epsilon / r2) * (2.0 * sr6 * sr6 - sr6);
        const double fx = fOverR * dx;
        const double fy = fOverR * dy;
        const double fz = fOverR * dz;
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