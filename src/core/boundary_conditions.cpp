#include "include/core/boundary_conditions.hpp"
#include <cmath>
#include <stdexcept>
namespace cb {
Vec3 BoundaryConditions::minimumImage(const Vec3& delta,const Boundary& boundary) {
    if (boundary.mode==BoundaryMode::Isolated) return delta;
    if (boundary.mode!=BoundaryMode::Periodic) throw std::invalid_argument("Invalid boundary mode");
    const Vec3& box=boundary.boxSize;
    if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x<=0.0 || box.y<=0.0 || box.z<=0.0) throw std::invalid_argument("Invalid periodic box");
    return {
        delta.x-box.x*std::round(delta.x/box.x),
        delta.y-box.y*std::round(delta.y/box.y),
        delta.z-box.z*std::round(delta.z/box.z)
    };
}
Vec3 BoundaryConditions::wrap(const Vec3& position,const Boundary& boundary) {
    if (boundary.mode==BoundaryMode::Isolated) return position;
    if (boundary.mode!=BoundaryMode::Periodic) throw std::invalid_argument("Invalid boundary mode");
    const Vec3& box=boundary.boxSize;
    if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x<=0.0 || box.y<=0.0 || box.z<=0.0) throw std::invalid_argument("Invalid periodic box");
    return {
        position.x-box.x*std::floor(position.x/box.x),
        position.y-box.y*std::floor(position.y/box.y),
        position.z-box.z*std::floor(position.z/box.z)
    };
}
}