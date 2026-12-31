#pragma once
#include "include/core/system.hpp"
#include "include/random/random_engine.hpp"

namespace cb {
bool initializeVelocities(System& system, double temperature, RandomEngine& random);
}