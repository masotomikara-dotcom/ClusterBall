#include "tests/builders/system_builder.hpp"
#include <random>
#include <cmath>
#include <stdexcept>

namespace cb::test {

SystemBuilder::SystemBuilder(const TestConfig& config)
    : config_(config) {
    if (config_.atomCount == 0 ||
        config_.Z == 0 ||
        !std::isfinite(config_.boxSize) ||
        !std::isfinite(config_.minDistance) ||
        config_.boxSize <= 0.0 ||
        config_.minDistance < 0.0 ||
        config_.minDistance >= config_.boxSize) {
        throw std::invalid_argument("Invalid TestConfig");
    }
}
System SystemBuilder::build() const {
    System system;
    std::mt19937 rng(config_.seed);
    std::uniform_real_distribution<double> dist(
        0.0, config_.boxSize
    );
    std::vector<Vec3> positions;
    positions.reserve(config_.atomCount);
    const double minDistance2 =
        config_.minDistance * config_.minDistance;
    for (std::size_t i = 0; i < config_.atomCount; ++i) {
        bool accepted = false;
        for (std::size_t attempt = 0; attempt < 10000; ++attempt) {
            Vec3 pos{dist(rng), dist(rng), dist(rng)};
            bool valid = true;
            for (const Vec3& other : positions) {
                const double dx = pos.x - other.x;
                const double dy = pos.y - other.y;
                const double dz = pos.z - other.z;
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < minDistance2) {
                    valid = false;
                    break;
                }
            }
            if (!valid) continue;
            positions.push_back(pos);
            accepted = true;
            break;
        }
        if (!accepted) {
            throw std::runtime_error("Cannot place all atoms");
        }
    }
    for (std::size_t i = 0; i < positions.size(); ++i) {
        Atom atom(
            static_cast<std::uint64_t>(i + 1),
            config_.Z,
            config_.N,
            positions[i],
            Vec3{0, 0, 0},
            0.0
        );
        system.addAtom(atom);
    }
    return system;
}
}