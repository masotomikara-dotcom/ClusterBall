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
    double mass; //amu
    Vec3 pos;
    Vec3 vel;
    Vec3 force;
    double charge = 0.0;
    Atom() = delete;
    Atom(uint64_t id, uint16_t Z, double mass, Vec3 pos, Vec3 vel = {}, double charge = 0.0);
};
} // namespace cb