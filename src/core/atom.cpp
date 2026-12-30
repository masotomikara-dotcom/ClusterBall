#include "include/core/atom.hpp"
#include <cmath>
#include <stdexcept>

namespace cb {
    Atom::Atom(uint64_t id, uint16_t Z, uint16_t N, double mass, Vec3 pos, Vec3 vel, double charge)
    : id(id), Z(Z), N(N), A(static_cast<uint16_t>(Z + N)), mass(mass), pos(pos), vel(vel), force{}, charge(charge)
{
    if (Z < 1 || Z > 118) throw std::invalid_argument("Invalid atomic number");
    if (N > 255) throw std::invalid_argument("Invalid neutron number");
    if (!std::isfinite(mass) || mass <= 0.0) throw std::invalid_argument("Invalid atomic mass");
    if (!std::isfinite(pos.x) || !std::isfinite(pos.y) || !std::isfinite(pos.z)) throw std::invalid_argument("Invalid position");
    if (!std::isfinite(vel.x) || !std::isfinite(vel.y) || !std::isfinite(vel.z)) throw std::invalid_argument("Invalid velocity");
    if (!std::isfinite(charge)) throw std::invalid_argument("Invalid charge");
}
}