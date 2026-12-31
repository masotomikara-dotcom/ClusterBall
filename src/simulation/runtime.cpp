#include "include/simulation/runtime.hpp"
#include <cmath>

namespace cb {
RuntimeResult runContinuous(SimulationSession& session, double dt, const std::function<bool()>& shouldStop, const std::function<void(double, double)>& checkpoint, std::uint64_t checkpointInterval) {
    RuntimeResult result;
    if (!std::isfinite(dt) || dt <= 0.0 || session.getState() != SessionState::Running) {
        result.failed = true;
        return result;
    }
    double potentialEnergy = 0.0;
    double kineticEnergy = 0.0;
    while (session.getState() == SessionState::Running) {
        if (shouldStop && shouldStop()) {
            result.stopRequested = true;
            break;
        }
        if (!session.advance(dt, &potentialEnergy, &kineticEnergy)) {
            result.failed = true;
            break;
        }
        ++result.steps;
        if (checkpoint && checkpointInterval != 0 && result.steps % checkpointInterval == 0) checkpoint(potentialEnergy, kineticEnergy);
    }
    session.pause();
    return result;
}
}