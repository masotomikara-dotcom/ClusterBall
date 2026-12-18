#include "include/cal/neighbor_list.hpp"
#include "include/core/boundary_conditions.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace cb {
NeighborList::NeighborList(double rCut, double rSkin)
    : rCut_(rCut), rSkin_(rSkin), listRadius_(rCut + rSkin), listRadius2_(listRadius_ * listRadius_) {
    if (!std::isfinite(rCut_) || !std::isfinite(rSkin_) || rCut_ <= 0.0 || rSkin_ < 0.0 ||
        !std::isfinite(listRadius_) || !std::isfinite(listRadius2_)) throw std::invalid_argument("Invalid neighbor list radius");
}
void NeighborList::build(const System& system) {
    const size_t n = system.size();
    if (n > std::numeric_limits<std::uint32_t>::max()) throw std::length_error("Too many atoms for NeighborPair index");
    const AtomData& atoms = system.data();
    if (atoms.posX.size() != n || atoms.posY.size() != n || atoms.posZ.size() != n) throw std::invalid_argument("Invalid position storage");
    const Boundary& boundary = system.getBoundary();
    if (boundary.mode == BoundaryMode::Periodic) {
        const Vec3& box = boundary.boxSize;
        if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x <= 0.0 || box.y <= 0.0 || box.z <= 0.0) throw std::invalid_argument("Invalid periodic box");
        if (listRadius_ >= 0.5 * std::min({box.x, box.y, box.z})) throw std::invalid_argument("Neighbor list radius violates minimum image limit");
    } else if (boundary.mode != BoundaryMode::Isolated) {
        throw std::invalid_argument("Invalid boundary mode");
    }
    built_ = false;
    pairs_.clear();
    buildBruteForce(system);
    saveReferencePositions(system);
    atomCount_ = n;
    structureVersion_ = system.getStructureVersion();
    ++rebuildCount_;
    built_ = true;
}
void NeighborList::buildBruteForce(const System& system) {
    const AtomData& atoms = system.data();
    const size_t n = system.size();
    const Boundary& boundary = system.getBoundary();
    for (size_t i = 0; i < n; ++i) {
        if (!std::isfinite(atoms.posX[i]) || !std::isfinite(atoms.posY[i]) || !std::isfinite(atoms.posZ[i])) throw std::invalid_argument("Non-finite atom position");
        for (size_t j = i + 1; j < n; ++j) {
            Vec3 delta{atoms.posX[i] - atoms.posX[j], atoms.posY[i] - atoms.posY[j], atoms.posZ[i] - atoms.posZ[j]};
            delta = BoundaryConditions::minimumImage(delta, boundary);
            const double r2 = delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
            if (!std::isfinite(r2)) throw std::invalid_argument("Invalid pair distance");
            if (r2 <= listRadius2_) pairs_.push_back({static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j)});
        }
    }
}
void NeighborList::saveReferencePositions(const System& system) {
    const AtomData& atoms = system.data();
    refX_ = atoms.posX;
    refY_ = atoms.posY;
    refZ_ = atoms.posZ;
}
bool NeighborList::needsRebuild(const System& system) const {
    if (!built_ || system.getStructureVersion() != structureVersion_ || system.size() != atomCount_) return true;
    if (refX_.size() != atomCount_ || refY_.size() != atomCount_ || refZ_.size() != atomCount_) return true;
    const AtomData& atoms = system.data();
    if (atoms.posX.size() != atomCount_ || atoms.posY.size() != atomCount_ || atoms.posZ.size() != atomCount_) return true;
    const Boundary& boundary = system.getBoundary();
    const double maxMove2 = 0.25 * rSkin_ * rSkin_;
    for (size_t i = 0; i < atomCount_; ++i) {
        Vec3 delta{atoms.posX[i] - refX_[i], atoms.posY[i] - refY_[i], atoms.posZ[i] - refZ_[i]};
        delta = BoundaryConditions::minimumImage(delta, boundary);
        const double move2 = delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
        if (!std::isfinite(move2) || move2 >= maxMove2) return true;
    }
    return false;
}
const std::vector<NeighborPair>& NeighborList::getPairs() const {
    return pairs_;
}
double NeighborList::getCutoff() const {
    return rCut_;
}
double NeighborList::getSkin() const {
    return rSkin_;
}
std::uint64_t NeighborList::getRebuildCount() const noexcept {
    return rebuildCount_;
}
}