#include "include/core/semf.hpp"
#include <cmath>

namespace cb {
namespace {
constexpr long double AV = 15.5L;
constexpr long double AS = 16.8L;
constexpr long double AC = 0.72L;
constexpr long double AA = 23.0L;
constexpr long double AP = 34.0L;
constexpr long double HYDROGEN_MASS_U = 1.00782503191L;
constexpr long double NEUTRON_MASS_U = 1.00866491590L;
constexpr long double MEV_PER_U = 931.49410242L;
}
bool calculateSEMF(uint8_t Z, uint8_t N, double& mass) {
    mass = 0.0;
    if (Z == 0) return false;
    const uint16_t A = static_cast<uint16_t>(Z) + N;
    if (A < 4) return false;
    const long double a = static_cast<long double>(A);
    const long double z = static_cast<long double>(Z);
    const long double n = static_cast<long double>(N);
    const long double a13 = std::cbrt(a);
    const long double a23 = a13 * a13;
    const long double asymmetry = a - 2.0L * z;
    const long double volume = AV * a;
    const long double surface = AS * a23;
    const long double coulomb = AC * z * (z - 1.0L) / a13;
    const long double symmetry = AA * asymmetry * asymmetry / a;
    long double pairing = 0.0L;
    if ((Z % 2) == 0 && (N % 2) == 0) {
        pairing = AP / std::pow(a, 0.75L);
    } else if ((Z % 2) != 0 && (N % 2) != 0) {
        pairing = -AP / std::pow(a, 0.75L);
    }
    const long double bindingEnergy = volume - surface - coulomb - symmetry + pairing;
    const long double atomicMass = z * HYDROGEN_MASS_U + n * NEUTRON_MASS_U - bindingEnergy / MEV_PER_U;
    if (!std::isfinite(bindingEnergy) || !std::isfinite(atomicMass) || atomicMass <= 0.0L) return false;
    const double result = static_cast<double>(atomicMass);
    if (!std::isfinite(result) || result <= 0.0) return false;
    mass = result;
    return true;
}
} // namespace cb