#include <stdio.h>
#include <cmath>
#include <unordered_set>
#include <algorithm>
#include "tests/builders/system_builder.hpp"
using namespace cb;
using namespace cb::test;

int main() {
    int failed = 0;
    auto check = [&](const char* name, bool result) {
        printf("%s: %s\n", name, result ? "PASS" : "FAIL");
        if (!result) failed++;
    };
    TestConfig config;
    SystemBuilder builder(config);
    System system = builder.build();
    System repeatedSystem = builder.build();
    const auto& data = system.data();
    const auto& repeated = repeatedSystem.data();
    const std::size_t n = system.size();
    check("Atom count", n == config.atomCount);
    bool coordinatesValid = true;
    bool distancesValid = true;
    bool reproducible = repeatedSystem.size() == n;
    bool uniqueIds = true;
    std::unordered_set<std::uint64_t> ids;
    const std::uint64_t expectedCount = 1 + step / 32;
    if (calculator.getNeighborRebuildCount() != expectedCount) {
    std::printf("Unexpected rebuild count at step %d: got %llu, expected %llu\n", step,
        static_cast<unsigned long long>(calculator.getNeighborRebuildCount()),
        static_cast<unsigned long long>(expectedCount)
    );
    multiStepPass = false;
    break;
}
    for (std::size_t i = 0; i < n; ++i) {
        const double x = data.posX[i];
        const double y = data.posY[i];
        const double z = data.posZ[i];
        if (!std::isfinite(x) || !std::isfinite(y) ||
            !std::isfinite(z) ||
            x < 0.0 || x > config.boxSize ||
            y < 0.0 || y > config.boxSize ||
            z < 0.0 || z > config.boxSize) {
            coordinatesValid = false;
        }
        if (data.Z[i] != config.Z) {
            coordinatesValid = false;
        }
        if (!ids.insert(data.id[i]).second) {
            uniqueIds = false;
        }
        if (i < repeatedSystem.size()) {
            if (data.posX[i] != repeated.posX[i] ||
                data.posY[i] != repeated.posY[i] ||
                data.posZ[i] != repeated.posZ[i]) {
                reproducible = false;
            }
        }
    }
    const double minDistance2 =
        config.minDistance * config.minDistance;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dx = data.posX[i] - data.posX[j];
            const double dy = data.posY[i] - data.posY[j];
            const double dz = data.posZ[i] - data.posZ[j];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < minDistance2) {
                distancesValid = false;
                break;
            }
        }
        if (!distancesValid) break;
    }
    check("Coordinates and atomic number", coordinatesValid);
    check("Minimum distance", distancesValid);
    check("Seed reproducibility", reproducible);
    check("Unique atom IDs", uniqueIds);
    printf("\nAtom count: %zu\n", n);
    printf("%d test(s) failed\n", failed);
    return failed == 0 ? 0 : 1;
}