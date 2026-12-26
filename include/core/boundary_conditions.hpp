#pragma once
#include "include/core/system.hpp"
#include <cmath>

namespace cb {
class BoundaryConditions {
public:
    static Vec3 minimumImage(const Vec3& delta, const Boundary& boundary);
    static Vec3 wrap(const Vec3& position, const Boundary& boundary);
    static inline Vec3 minimumImageUnchecked(const Vec3& delta, const Boundary& boundary) noexcept {
        if (boundary.mode == BoundaryMode::Isolated) return delta;
        const Vec3& box = boundary.boxSize;
        return {
            delta.x - box.x * std::round(delta.x / box.x),
            delta.y - box.y * std::round(delta.y / box.y),
            delta.z - box.z * std::round(delta.z / box.z)
        };
    }
    static inline Vec3 wrapUnchecked(const Vec3& position, const Boundary& boundary) noexcept {
        if (boundary.mode == BoundaryMode::Isolated) return position;
        const Vec3& box = boundary.boxSize;
        return {
            position.x - box.x * std::floor(position.x / box.x),
            position.y - box.y * std::floor(position.y / box.y),
            position.z - box.z * std::floor(position.z / box.z)
        };
    }
};
}