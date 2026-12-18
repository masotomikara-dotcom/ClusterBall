#pragma once

#include <cstdint>

namespace cb::units {
constexpr double dipScale = 10000.0;
constexpr double dipInvScale = 1.0 / dipScale;
int16_t encodeDip(double value);
double decodeDip(int16_t value);
}