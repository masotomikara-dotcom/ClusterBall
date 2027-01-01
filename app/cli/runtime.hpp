#pragma once
#include "include/core/simulation_session.hpp"
#include <cstdint>
#include <functional>

namespace cb {
constexpr double DEFAULT_TIME_STEP_PS = 0.001;
struct RuntimeResult {
    std::uint64_t steps = 0;
    bool stopRequested = false;
    bool failed = false;
};
RuntimeResult runContinuous(SimulationSession& session, double dt, const std::function<bool()>& shouldStop, const std::function<void(double, double)>& checkpoint, std::uint64_t checkpointInterval = 10000, const std::function<void(std::uint64_t, double, double)>& progress = {});
}