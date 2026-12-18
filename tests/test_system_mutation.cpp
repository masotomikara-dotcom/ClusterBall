#include <cstdio>
#include <stdexcept>
#include "include/core/system.hpp"
#include "include/cal/calculator.hpp"
using namespace cb;
int main() {
    System system;
    const uint64_t id1 = system.addAtom(1, 1.008, {0.0, 0.0, 0.0});
    const uint64_t id2 = system.addAtom(8, 15.999, {3.0, 0.0, 0.0});
    const uint64_t id3 = system.addAtom(1, 1.008, {6.0, 0.0, 0.0});
    if (id1 != 1 || id2 != 2 || id3 != 3 || system.size() != 3 || system.getStructureVersion() != 3) return 1;
    const uint64_t version = system.getStructureVersion();
    if (system.removeAtom(999) || system.getStructureVersion() != version) return 2;
    if (!system.removeAtom(id2) || system.size() != 2 || system.getStructureVersion() != version + 1) return 3;
    const AtomData& data = system.data();
    if (data.id[0] != id1 || data.id[1] != id3) return 4;
    if (data.Z.size() != 2 || data.mass.size() != 2 || data.posX.size() != 2 || data.posY.size() != 2 || data.posZ.size() != 2) return 5;
    if (data.velX.size() != 2 || data.velY.size() != 2 || data.velZ.size() != 2 || data.forceX.size() != 2 || data.forceY.size() != 2 || data.forceZ.size() != 2) return 6;
    if (data.charge.size() != 2 || data.dipX.size() != 2 || data.dipY.size() != 2 || data.dipZ.size() != 2) return 7;
    const uint64_t id4 = system.addAtom(6, 12.011, {9.0, 0.0, 0.0});
    if (id4 != 4 || system.data().id[2] != 4 || system.getStructureVersion() != version + 2) return 8;
    try {
        system.addAtom(0, 1.0, {0.0, 0.0, 0.0});
        return 9;
    } catch (const std::invalid_argument&) {}
    if (system.size() != 3 || system.getStructureVersion() != version + 2) return 10;
    System neighborSystem;
    neighborSystem.addAtom(1, 1.008, {0.0, 0.0, 0.0});
    neighborSystem.addAtom(1, 1.008, {4.0, 0.0, 0.0});
    Calculator calculator(0.5, 3.0, 8.0, 1.0);
    double energy = 0.0;
    if (!calculator.calculate(neighborSystem, &energy) || calculator.getNeighborRebuildCount() != 1) return 11;
    const uint64_t oldId = neighborSystem.data().id[0];
    if (!neighborSystem.removeAtom(oldId)) return 12;
    neighborSystem.addAtom(1, 1.008, {12.0, 0.0, 0.0});
    if (neighborSystem.size() != 2) return 13;
    if (!calculator.calculate(neighborSystem, &energy) || calculator.getNeighborRebuildCount() != 2) return 14;
    std::printf("[PASS] System mutation and NeighborList invalidation\n");
    return 0;
}