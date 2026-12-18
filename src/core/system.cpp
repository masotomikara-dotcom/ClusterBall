#include "include/core/system.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_set>
namespace cb {
namespace {
template<typename T>
void reserveForAppend(std::vector<T>& values, size_t required) {
    if (values.capacity() >= required) return;
    const size_t maxCapacity = values.max_size();
    size_t nextCapacity = values.capacity() == 0 ? 1 : values.capacity();
    if (nextCapacity <= maxCapacity / 2) nextCapacity *= 2;
    else nextCapacity = maxCapacity;
    if (nextCapacity < required) nextCapacity = required;
    values.reserve(nextCapacity);
}
}
System::System(Boundary boundary) : boundary_(boundary) {
    validateBoundary();
}
System::System(const std::vector<Atom>& atoms, Boundary boundary) : boundary_(boundary) {
    validateBoundary();
    const size_t n = atoms.size();
    atoms_.id.reserve(n);
    atoms_.Z.reserve(n);
    atoms_.mass.reserve(n);
    atoms_.posX.reserve(n);
    atoms_.posY.reserve(n);
    atoms_.posZ.reserve(n);
    atoms_.velX.reserve(n);
    atoms_.velY.reserve(n);
    atoms_.velZ.reserve(n);
    atoms_.forceX.reserve(n);
    atoms_.forceY.reserve(n);
    atoms_.forceZ.reserve(n);
    atoms_.charge.reserve(n);
    atoms_.dipX.reserve(n);
    atoms_.dipY.reserve(n);
    atoms_.dipZ.reserve(n);
    std::unordered_set<uint64_t> ids;
    ids.reserve(n);
    for (const Atom& atom : atoms) {
        validateAtom(atom);
        if (!ids.insert(atom.id).second) throw std::invalid_argument("Duplicate atom ID");
        appendAtom(atom);
        updateNextAtomId(atom.id);
        ++structureVersion_;
    }
}
void System::validateAtom(const Atom& atom) const {
    if (atom.Z < 1 || atom.Z > 118) throw std::invalid_argument("Invalid atomic number");
    if (!std::isfinite(atom.mass) || atom.mass <= 0.0) throw std::invalid_argument("Invalid atomic mass");
    if (!std::isfinite(atom.pos.x) || !std::isfinite(atom.pos.y) || !std::isfinite(atom.pos.z)) throw std::invalid_argument("Invalid atom position");
    if (!std::isfinite(atom.vel.x) || !std::isfinite(atom.vel.y) || !std::isfinite(atom.vel.z)) throw std::invalid_argument("Invalid atom velocity");
    if (!std::isfinite(atom.charge)) throw std::invalid_argument("Invalid atom charge");
}
void System::validateStorage() const {
    const size_t n = atoms_.id.size();
    if (atoms_.Z.size() != n || atoms_.mass.size() != n ||
        atoms_.posX.size() != n || atoms_.posY.size() != n || atoms_.posZ.size() != n ||
        atoms_.velX.size() != n || atoms_.velY.size() != n || atoms_.velZ.size() != n ||
        atoms_.forceX.size() != n || atoms_.forceY.size() != n || atoms_.forceZ.size() != n ||
        atoms_.charge.size() != n || atoms_.dipX.size() != n || atoms_.dipY.size() != n || atoms_.dipZ.size() != n) {
        throw std::logic_error("System SoA storage is inconsistent");
    }
}
void System::reserveAtomSlot(size_t required) {
    reserveForAppend(atoms_.id, required);
    reserveForAppend(atoms_.Z, required);
    reserveForAppend(atoms_.mass, required);
    reserveForAppend(atoms_.posX, required);
    reserveForAppend(atoms_.posY, required);
    reserveForAppend(atoms_.posZ, required);
    reserveForAppend(atoms_.velX, required);
    reserveForAppend(atoms_.velY, required);
    reserveForAppend(atoms_.velZ, required);
    reserveForAppend(atoms_.forceX, required);
    reserveForAppend(atoms_.forceY, required);
    reserveForAppend(atoms_.forceZ, required);
    reserveForAppend(atoms_.charge, required);
    reserveForAppend(atoms_.dipX, required);
    reserveForAppend(atoms_.dipY, required);
    reserveForAppend(atoms_.dipZ, required);
}
void System::appendAtom(const Atom& atom) {
    reserveAtomSlot(size() + 1);
    atoms_.id.push_back(atom.id);
    atoms_.Z.push_back(atom.Z);
    atoms_.mass.push_back(atom.mass);
    atoms_.posX.push_back(atom.pos.x);
    atoms_.posY.push_back(atom.pos.y);
    atoms_.posZ.push_back(atom.pos.z);
    atoms_.velX.push_back(atom.vel.x);
    atoms_.velY.push_back(atom.vel.y);
    atoms_.velZ.push_back(atom.vel.z);
    atoms_.forceX.push_back(0.0);
    atoms_.forceY.push_back(0.0);
    atoms_.forceZ.push_back(0.0);
    atoms_.charge.push_back(atom.charge);
    atoms_.dipX.push_back(0);
    atoms_.dipY.push_back(0);
    atoms_.dipZ.push_back(0);
}
void System::updateNextAtomId(uint64_t id) noexcept {
    if (atomIdExhausted_ || id < nextAtomId_) return;
    if (id == std::numeric_limits<uint64_t>::max()) {
        atomIdExhausted_ = true;
        return;
    }
    nextAtomId_ = id + 1;
}
void System::addAtom(const Atom& atom) {
    validateStorage();
    validateAtom(atom);
    if (structureVersion_ == std::numeric_limits<uint64_t>::max()) throw std::overflow_error("System structure version overflow");
    if (std::find(atoms_.id.begin(), atoms_.id.end(), atom.id) != atoms_.id.end()) throw std::invalid_argument("Duplicate atom ID");
    appendAtom(atom);
    updateNextAtomId(atom.id);
    ++structureVersion_;
}
uint64_t System::addAtom(uint16_t Z, double mass, const Vec3& position, const Vec3& velocity, double charge) {
    validateStorage();
    if (atomIdExhausted_) throw std::overflow_error("Atom ID space exhausted");
    if (structureVersion_ == std::numeric_limits<uint64_t>::max()) throw std::overflow_error("System structure version overflow");
    const uint64_t id = nextAtomId_;
    const Atom atom(id, Z, mass, position, velocity, charge);
    appendAtom(atom);
    updateNextAtomId(id);
    ++structureVersion_;
    return id;
}
bool System::removeAtom(uint64_t id) {
    validateStorage();
    const auto it = std::find(atoms_.id.begin(), atoms_.id.end(), id);
    if (it == atoms_.id.end()) return false;
    if (structureVersion_ == std::numeric_limits<uint64_t>::max()) throw std::overflow_error("System structure version overflow");
    const size_t index = static_cast<size_t>(it - atoms_.id.begin());
    const auto eraseAt = [index](auto& values) {
        values.erase(values.begin() + static_cast<std::ptrdiff_t>(index));
    };
    eraseAt(atoms_.id);
    eraseAt(atoms_.Z);
    eraseAt(atoms_.mass);
    eraseAt(atoms_.posX);
    eraseAt(atoms_.posY);
    eraseAt(atoms_.posZ);
    eraseAt(atoms_.velX);
    eraseAt(atoms_.velY);
    eraseAt(atoms_.velZ);
    eraseAt(atoms_.forceX);
    eraseAt(atoms_.forceY);
    eraseAt(atoms_.forceZ);
    eraseAt(atoms_.charge);
    eraseAt(atoms_.dipX);
    eraseAt(atoms_.dipY);
    eraseAt(atoms_.dipZ);
    ++structureVersion_;
    return true;
}
size_t System::size() const noexcept {
    return atoms_.id.size();
}
uint64_t System::getStructureVersion() const noexcept {
    return structureVersion_;
}
const AtomData& System::data() const noexcept {
    return atoms_;
}
AtomData& System::data() noexcept {
    return atoms_;
}
const Boundary& System::getBoundary() const noexcept {
    return boundary_;
}
void System::validateBoundary() const {
    if (boundary_.mode != BoundaryMode::Periodic && boundary_.mode != BoundaryMode::Isolated) throw std::invalid_argument("Invalid boundary mode");
    if (boundary_.mode == BoundaryMode::Isolated) return;
    const Vec3& box = boundary_.boxSize;
    if (!std::isfinite(box.x) || !std::isfinite(box.y) || !std::isfinite(box.z) || box.x <= 0.0 || box.y <= 0.0 || box.z <= 0.0) throw std::invalid_argument("Invalid periodic box");
}
}