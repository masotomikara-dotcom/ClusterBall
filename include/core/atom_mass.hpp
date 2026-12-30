#pragma once
#include <cstdint>

namespace cb {
// Mass [u] from (Z, N) via ElementDatabase (.inc table), SEMF fallback. Returns false if unresolved.
bool resolveAtomMass(uint16_t Z, uint16_t N, double& mass);
} // namespace cb
