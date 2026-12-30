#pragma once
#include <cstdint>

namespace cb {
struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};
struct Atom {
    uint64_t id = 0;
    uint16_t Z = 1; //Z = proton
    uint16_t N = 0; //N = neutron
    uint16_t A = 1; //A = mass number (Z + N)
    double mass; //u
    Vec3 pos;
    Vec3 vel;
    Vec3 force;
    double charge = 0.0;
    Atom() = delete;
    Atom(uint64_t id, uint16_t Z, uint16_t N, double mass, Vec3 pos, Vec3 vel = {}, double charge = 0.0);
};
} // namespace cb