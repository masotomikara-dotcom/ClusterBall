#include "include/core/atom_mass.hpp"
#include "include/core/element_database.hpp"

namespace cb {
bool resolveAtomMass(uint16_t Z, uint16_t N, double& mass) {
    mass = 0.0;
    if (Z < 1 || Z > 118 || N > 255) return false;
    ElementData data;
    ElementDatabase database;
    if (!database.get(static_cast<uint8_t>(Z), static_cast<uint8_t>(N), data) || !data.hasMass) return false;
    mass = data.mass;
    return true;
}
} // namespace cb
