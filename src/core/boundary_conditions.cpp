#include "include/core/boundary_conditions.hpp"
#include <cmath>
#include <stdexcept>
namespace cb {
Vec3 BoundaryConditions::minimumImage(const Vec3& delta,const Boundary& boundary) {
    if (boundary.mode==BoundaryMode::Isolated) return delta;
    if (boundary.mode!=BoundaryMode::Periodic) throw std::invalid_argument("Invalid boundary mode");
    const Vec3& box=boundary.boxSize;
    if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x<=0.0 || box.y<=0.0 || box.z<=0.0) throw std::invalid_argument("Invalid periodic box");
    return minimumImageUnchecked(delta, boundary);
}
Vec3 BoundaryConditions::wrap(const Vec3& position,const Boundary& boundary) {
    if (boundary.mode==BoundaryMode::Isolated) return position;
    if (boundary.mode!=BoundaryMode::Periodic) throw std::invalid_argument("Invalid boundary mode");
    const Vec3& box=boundary.boxSize;
    if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x<=0.0 || box.y<=0.0 || box.z<=0.0) throw std::invalid_argument("Invalid periodic box");
    return wrapUnchecked(position, boundary);
}
}