#pragma once
#include "include/core/atom.hpp"
#include <cstddef>
#include <cstdint>
#include <vector>
namespace cb {
enum class BoundaryMode {
    Isolated,
    Periodic
};
struct Boundary {
    BoundaryMode mode = BoundaryMode::Isolated;
    Vec3 boxSize{};
};
struct AtomData {
    std::vector<uint64_t> id;
    std::vector<uint16_t> Z;
    std::vector<uint16_t> N;
    std::vector<uint16_t> A;
    std::vector<double> mass;
    std::vector<double> posX, posY, posZ;
    std::vector<double> velX, velY, velZ;
    std::vector<double> forceX, forceY, forceZ;
    std::vector<double> charge;
    std::vector<int16_t> dipX, dipY, dipZ;
};
class System {
public:
    System(Boundary boundary = {});
    System(const std::vector<Atom>& atoms, Boundary boundary = {});
    void addAtom(const Atom& atom);
    uint64_t addAtom(uint16_t Z, uint16_t N, const Vec3& position, const Vec3& velocity = {}, double charge = 0.0);
    bool removeAtom(uint64_t id);
    size_t size() const noexcept;
    uint64_t getStructureVersion() const noexcept;
    const AtomData& data() const noexcept;
    AtomData& data() noexcept;
    const Boundary& getBoundary() const noexcept;
private:
    AtomData atoms_;
    Boundary boundary_;
    uint64_t structureVersion_ = 0;
    uint64_t nextAtomId_ = 1;
    void reserveAtomSlot(size_t required);
    void appendAtom(const Atom& atom);
    void updateNextAtomId(uint64_t id) noexcept;
    void validateAtom(const Atom& atom) const;
    void validateStorage() const;
    void validateBoundary() const;
};
}