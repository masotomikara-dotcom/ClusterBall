#pragma once
#include "include/core/system.hpp"

namespace cb {
class BoundaryConditions {
public:
    static Vec3 minimumImage(const Vec3& delta,const Boundary& boundary);
    static Vec3 wrap(const Vec3& position,const Boundary& boundary);
};
}