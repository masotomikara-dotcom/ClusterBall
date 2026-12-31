#pragma once
#include "include/core/system.hpp"
#include "include/random/random_engine.hpp"
#include <cstdint>
#include <filesystem>
#include <string>

namespace cb {
struct PersistedState {
    System system;
    bool initialized = false;
    std::uint64_t seed = DEFAULT_RANDOM_SEED;
};
class StateStore {
public:
    explicit StateStore(std::filesystem::path path);
    const std::filesystem::path& path() const noexcept;
    std::filesystem::path lockPath() const;
    std::filesystem::path controlPath() const;
    bool prepare(std::string& error) const;
    bool load(PersistedState& state, std::string& error) const;
    bool save(const PersistedState& state, std::string& error) const;
    bool requestControl(char command, std::string& error) const;
    bool consumeControl(char& command) const;
    bool clearControl(std::string& error) const;
private:
    std::filesystem::path path_;
};
}