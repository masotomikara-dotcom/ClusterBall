#include "include/thermodynamics/temperature.hpp"
#include "include/core/system.hpp"
#include <cmath>
#include <cstddef>
#include <limits>

namespace cb {
namespace {
constexpr double GAS_R = 0.00831446261815324;
}
double calculateTemperature(const System& system, double kineticEnergy) noexcept {
    const std::size_t n = system.size();
    if (n < 2 || !std::isfinite(kineticEnergy)) return std::numeric_limits<double>::quiet_NaN();
    const double degreesOfFreedom = 3.0 * static_cast<double>(n) - 3.0;
    return 2.0 * kineticEnergy / (degreesOfFreedom * GAS_R);
}
}