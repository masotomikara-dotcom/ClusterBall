#include <cmath>
#include <cstdio>
#include "include/core/element_database.hpp"
#include "include/core/semf.hpp"
using namespace cb;

int main() {
    ElementDatabase database;
    ElementData data;
    uint32_t total = 0;
    uint32_t evaluated = 0;
    uint32_t estimated = 0;
    uint32_t semiEmpirical = 0;
    for (uint16_t z = 1; z <= 26; ++z) {
        for (uint16_t n = 0; n <= 255; ++n) {
            if (!database.get(static_cast<uint8_t>(z), static_cast<uint8_t>(n), data)) continue;
            ++total;
            if (data.Z != z || data.N != n || data.A != z + n) return 1;
            if (!data.hasMass || !std::isfinite(data.mass) || data.mass <= 0.0) return 2;
            if (data.hasUncertainty && (!std::isfinite(data.uncertainty) || data.uncertainty < 0.0)) return 3;
            if (data.source == MassSource::Evaluated) ++evaluated;
            else if (data.source == MassSource::Estimated) ++estimated;
            else if (data.source == MassSource::SemiEmpirical) ++semiEmpirical;
            else return 4;
        }
    }
    if (total != 586 || evaluated != 454 || estimated != 132 || semiEmpirical != 0) return 5;
    if (!database.get(1, 0, data)) return 6;
    if (std::fabs(data.mass - 1.00782503191) > 1e-10) return 7;
    if (data.source != MassSource::Evaluated || !data.hasUncertainty) return 8;
    if (!database.get(1, 1, data)) return 9;
    if (std::fabs(data.mass - 2.01410177784) > 1e-10) return 10;
    if (!database.get(6, 6, data)) return 11;
    if (std::fabs(data.mass - 12.0) > 1e-10) return 12;
    data.mass = 123.0;
    if (database.get(26, 255, data)) return 13;
    if (data.hasMass || data.mass != 0.0) return 14;
    double semfMass = 0.0;
    if (calculateSEMF(0, 6, semfMass)) return 15;
    if (calculateSEMF(1, 0, semfMass)) return 16;
    if (!calculateSEMF(6, 6, semfMass)) return 17;
    if (!std::isfinite(semfMass) || semfMass <= 0.0) return 18;
    if (std::fabs(semfMass - 11.998260737388717) > 1e-9) return 19;
    std::printf("Records: %u\n", total);
    std::printf("Evaluated: %u\n", evaluated);
    std::printf("Estimated: %u\n", estimated);
    std::printf("Semi empirical: %u\n", semiEmpirical);
    std::printf("SEMF C12 mass: %.12f u\n", semfMass);
    std::printf("ok for ElementDatabase and SEMF\n");
    return 0;
}