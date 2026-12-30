#pragma once
#include <cstddef>
#include <cstdint>
namespace cb::test {

struct TestConfig {
    std::size_t atomCount = 500;
    std::uint16_t Z = 1;
    std::uint16_t N = 0;
    double boxSize = 40.0;
    double minDistance = 2.8;
    std::uint32_t seed = 7;
};
}