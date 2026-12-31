#include "include/simulation/state_store.hpp"
#include "include/core/atom.hpp"
#include "include/core/atom_mass.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iterator>
#include <limits>
#include <system_error>
#include <utility>
#include <vector>

namespace cb {
namespace {
constexpr char STATE_MAGIC[8] = {'C', 'B', 'S', 'T', 'A', 'T', 'E', '1'};
constexpr std::uint32_t STATE_VERSION = 1;
constexpr std::uint64_t MAX_ATOMS = 10000000;
template<typename T>
bool writeValue(std::ofstream& output, const T& value) {
    output.write(reinterpret_cast<const char*>(&value), sizeof(T));
    return static_cast<bool>(output);
}
template<typename T>
bool readValue(std::ifstream& input, T& value) {
    input.read(reinterpret_cast<char*>(&value), sizeof(T));
    return static_cast<bool>(input);
}
}
StateStore::StateStore(std::filesystem::path path) : path_(std::move(path)) {}
const std::filesystem::path& StateStore::path() const noexcept {
    return path_;
}
std::filesystem::path StateStore::lockPath() const {
    return std::filesystem::path(path_.string() + ".lock");
}
std::filesystem::path StateStore::controlPath() const {
    return std::filesystem::path(path_.string() + ".control");
}
bool StateStore::prepare(std::string& error) const {
    const auto parent = path_.parent_path();
    if (parent.empty()) return true;
    std::error_code ec;
    std::filesystem::create_directories(parent, ec);
    if (ec) {
        error = "Cannot create state directory: " + ec.message();
        return false;
    }
    return true;
}
bool StateStore::load(PersistedState& state, std::string& error) const {
    state = PersistedState{};
    std::error_code ec;
    const bool present = std::filesystem::exists(path_, ec);
    if (ec) {
        error = "Cannot inspect state file: " + ec.message();
        return false;
    }
    if (!present) return true;
    std::ifstream input(path_, std::ios::binary);
    if (!input) {
        error = "Cannot open state file.";
        return false;
    }
    char magic[sizeof(STATE_MAGIC)]{};
    std::uint32_t version = 0;
    std::uint8_t initialized = 0;
    std::uint64_t seed = 0;
    std::uint64_t count = 0;
    if (!input.read(magic, sizeof(magic)) || !readValue(input, version) || !readValue(input, initialized) ||
        !readValue(input, seed) || !readValue(input, count)) {
        error = "State file header is incomplete.";
        return false;
    }
    if (!std::equal(std::begin(STATE_MAGIC), std::end(STATE_MAGIC), std::begin(magic)) ||
        version != STATE_VERSION || initialized > 1 || count > MAX_ATOMS) {
        error = "State file header is invalid or unsupported.";
        return false;
    }
    std::vector<Atom> atoms;
    atoms.reserve(static_cast<std::size_t>(count));
    std::vector<std::array<std::int16_t, 3>> dipoles;
    dipoles.reserve(static_cast<std::size_t>(count));
    for (std::uint64_t i = 0; i < count; ++i) {
        std::uint64_t id = 0;
        std::uint16_t Z = 0;
        std::uint16_t N = 0;
        double mass = 0.0;
        double px = 0.0, py = 0.0, pz = 0.0;
        double vx = 0.0, vy = 0.0, vz = 0.0;
        double charge = 0.0;
        std::array<std::int16_t, 3> dipole{};
        if (!readValue(input, id) || !readValue(input, Z) || !readValue(input, N) || !readValue(input, mass) ||
            !readValue(input, px) || !readValue(input, py) || !readValue(input, pz) ||
            !readValue(input, vx) || !readValue(input, vy) || !readValue(input, vz) ||
            !readValue(input, charge) || !readValue(input, dipole[0]) || !readValue(input, dipole[1]) || !readValue(input, dipole[2])) {
            error = "State file atom data is incomplete.";
            return false;
        }
        try {
            atoms.emplace_back(id, Z, N, mass, Vec3{px, py, pz}, Vec3{vx, vy, vz}, charge);
        } catch (const std::exception& exception) {
            error = std::string("State file contains an invalid atom: ") + exception.what();
            return false;
        }
        dipoles.push_back(dipole);
    }
    if (input.peek() != std::char_traits<char>::eof()) {
        error = "State file contains trailing data.";
        return false;
    }
    try {
        state.system = System(atoms);
    } catch (const std::exception& exception) {
        error = std::string("State file system is invalid: ") + exception.what();
        return false;
    }
    AtomData& data = state.system.data();
    for (std::size_t i = 0; i < dipoles.size(); ++i) {
        data.dipX[i] = dipoles[i][0];
        data.dipY[i] = dipoles[i][1];
        data.dipZ[i] = dipoles[i][2];
    }
    state.initialized = initialized != 0;
    state.seed = seed;
    if (state.initialized && state.system.size() == 0) {
        error = "An initialized state cannot contain zero atoms.";
        return false;
    }
    return true;
}
bool StateStore::save(const PersistedState& state, std::string& error) const {
    if (!prepare(error)) return false;
    const AtomData& atoms = state.system.data();
    const std::size_t n = state.system.size();
    if (n > MAX_ATOMS || atoms.id.size() != n || atoms.Z.size() != n || atoms.N.size() != n || atoms.mass.size() != n ||
        atoms.posX.size() != n || atoms.posY.size() != n || atoms.posZ.size() != n ||
        atoms.velX.size() != n || atoms.velY.size() != n || atoms.velZ.size() != n ||
        atoms.charge.size() != n || atoms.dipX.size() != n || atoms.dipY.size() != n || atoms.dipZ.size() != n) {
        error = "System storage is inconsistent; state was not saved.";
        return false;
    }
    std::filesystem::path temporary(path_.string() + ".tmp");
    std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
    if (!output) {
        error = "Cannot open temporary state file.";
        return false;
    }
    const std::uint32_t version = STATE_VERSION;
    const std::uint8_t initialized = state.initialized ? 1 : 0;
    const std::uint64_t seed = state.seed;
    const std::uint64_t count = static_cast<std::uint64_t>(n);
    bool ok = static_cast<bool>(output.write(STATE_MAGIC, sizeof(STATE_MAGIC))) &&
        writeValue(output, version) && writeValue(output, initialized) && writeValue(output, seed) && writeValue(output, count);
    for (std::size_t i = 0; ok && i < n; ++i) {
        ok = writeValue(output, atoms.id[i]) && writeValue(output, atoms.Z[i]) && writeValue(output, atoms.N[i]) &&
            writeValue(output, atoms.mass[i]) && writeValue(output, atoms.posX[i]) && writeValue(output, atoms.posY[i]) &&
            writeValue(output, atoms.posZ[i]) && writeValue(output, atoms.velX[i]) && writeValue(output, atoms.velY[i]) &&
            writeValue(output, atoms.velZ[i]) && writeValue(output, atoms.charge[i]) && writeValue(output, atoms.dipX[i]) &&
            writeValue(output, atoms.dipY[i]) && writeValue(output, atoms.dipZ[i]);
    }
    output.flush();
    ok = ok && static_cast<bool>(output);
    output.close();
    if (!ok) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        error = "Could not write complete state file.";
        return false;
    }
    if (std::rename(temporary.c_str(), path_.c_str()) != 0) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        error = "Could not atomically replace state file.";
        return false;
    }
    return true;
}
bool StateStore::requestControl(char command, std::string& error) const {
    if (command != 'P' && command != 'S') {
        error = "Invalid runtime control command.";
        return false;
    }
    if (!prepare(error)) return false;
    const std::filesystem::path target = controlPath();
    const std::filesystem::path temporary(target.string() + ".tmp");
    {
        std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
        if (!output || !output.put(command) || !output.flush()) {
            error = "Could not write runtime control request.";
            return false;
        }
    }
    if (std::rename(temporary.c_str(), target.c_str()) != 0) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        error = "Could not publish runtime control request.";
        return false;
    }
    return true;
}
bool StateStore::consumeControl(char& command) const {
    std::ifstream input(controlPath(), std::ios::binary);
    if (!input) return false;
    command = 0;
    input.get(command);
    input.close();
    std::error_code ignored;
    std::filesystem::remove(controlPath(), ignored);
    return command == 'P' || command == 'S';
}
bool StateStore::clearControl(std::string& error) const {
    std::error_code ec;
    std::filesystem::remove(controlPath(), ec);
    if (ec) {
        error = "Could not clear runtime control request: " + ec.message();
        return false;
    }
    const std::filesystem::path temporary(controlPath().string() + ".tmp");
    std::filesystem::remove(temporary, ec);
    return true;
}