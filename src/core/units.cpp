#include "include/core/units.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cb::units {
int16_t encodeDip(double value) {
    if (!std::isfinite(value)) throw std::invalid_argument("Invalid dip value");
    const double scaled = std::round(value * dipScale);
    if (scaled < std::numeric_limits<int16_t>::min() || scaled > std::numeric_limits<int16_t>::max()) throw std::out_of_range("Dip overflow");
    return static_cast<int16_t>(scaled);
}
double decodeDip(int16_t value) {
    return static_cast<double>(value) * dipInvScale;
}
}